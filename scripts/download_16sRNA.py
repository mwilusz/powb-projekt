#!/usr/bin/env python
'''
Pobiera sekwencje 16S rRNA dla wszystkich organizmow z tabeli.

Numery dostepu odczytuje z bazy TEMPURA (kolumna 16S_accssion),
dopasowujac rekordy po pelnej nazwie gatunku. Dla organizmow, ktorych
w TEMPURA nie ma, wyszukuje rekord w bazie NCBI Nucleotide.

Baza TEMPURA czasem podaje numer calego genomu zamiast samego genu,
dlatego przed pobraniem sprawdzana jest dlugosc kazdego rekordu.
Rekordy za dlugie sa zastepowane wynikiem wyszukiwania w NCBI.

Wszystkie sekwencje pobierane sa jednym zapytaniem zbiorczym, co pozwala
uniknac przeciazenia serwera. Kazda zapisywana jest osobno jako:
<outdir>/<organism>_16sRNA.fasta

Uzycie:
    download_16sRNA.py --input input/data_id.tsv \
                       --tempura input/tempure_dataset.csv \
                       --outdir output/16s --email adres@example.com
'''

import argparse
import csv
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request

EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils'

# Nazwy kolumn w pliku TEMPURA
COL_SPECIES = 'genus_and_species'
COL_STRAIN = 'strain'
COL_16S = '16S_accssion'

# Zapytania do NCBI
QUERIES = [
    'txid{taxid}[Organism:exp] AND biomol_rrna[PROP] AND 1200:1600[SLEN]',
    '"{species}"[Organism] AND biomol_rrna[PROP] AND 1200:1600[SLEN]',
    '"{species}"[Organism] AND "16S ribosomal RNA"[Title] AND 1200:1600[SLEN]',
]

EMPTY = ('', 'NA', 'N/A', '-', 'NONE')

MIN_LEN = 1000     # najkrotsza akceptowana sekwencja [nukleotydy]
MAX_LEN = 2500     # najdluzsza akceptowana sekwencja (wyzej to juz genom)
DELAY = 0.4        # przerwa miedzy zapytaniami [s]
RETRIES = 4        # liczba prob przy bledzie serwera
BATCH = 100        # ile rekordow obslugiwac jednym zapytaniem


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', required=True,
        help='Tabela organizmow (TSV)')
    parser.add_argument('--tempura', required=True,
        help='Plik bazy TEMPURA (CSV)')
    parser.add_argument('--outdir', required=True,
        help='Katalog na pliki FASTA z sekwencjami 16S rRNA')
    parser.add_argument('--species-col', default='species',
        help='Kolumna z pelna nazwa gatunku (domyslnie: species)')
    parser.add_argument('--email', default='',
        help='Adres e-mail przekazywany do NCBI (zalecany przez baze)')
    return parser.parse_args()



def eutils(tool, params, email=''):
    '''Wysyla zapytanie do E-utilities NCBI, ponawiajac je przy bledzie.

    NCBI odrzuca zapytania przy zbyt duzym obciazeniu (blad 429 lub 5xx).
    W takim przypadku czekamy coraz dluzej i probujemy ponownie.
    '''
    params = dict(params, tool='powb-projekt')
    if email:
        params['email'] = email

    url = f'{EUTILS}/{tool}.fcgi?' + urllib.parse.urlencode(params)

    for attempt in range(1, RETRIES + 1):
        try:
            request = urllib.request.Request(
                url, headers={'User-Agent': 'powb-projekt/1.0'})
            with urllib.request.urlopen(request, timeout=180) as response:
                return response.read().decode()
        except (urllib.error.HTTPError, urllib.error.URLError,
                TimeoutError) as error:
            if attempt == RETRIES:
                raise
            wait = DELAY * 2 ** attempt     # 0.8, 1.6, 3.2 sekundy
            print(f'  blad NCBI ({error}), ponawiam za {wait:.1f} s '
                  f'[proba {attempt}/{RETRIES}]')
            time.sleep(wait)


def search_ncbi(taxid, species, email):
    '''Wyszukuje w NCBI rekord 16S rRNA, probujac kolejnych zapytan.

    Returns:
        Identyfikator rekordu albo None, gdy nic nie znaleziono.
    '''
    for template in QUERIES:
        query = template.format(taxid=taxid, species=species)
        time.sleep(DELAY)
        result = eutils('esearch', {
            'db': 'nuccore', 'term': query, 'retmax': '1', 'retmode': 'json'
        }, email)
        idlist = json.loads(result)['esearchresult']['idlist']
        if idlist:
            return idlist[0]
    return None


def summarize(ids, email):
    '''Pobiera z NCBI numery dostepu i dlugosci rekordow.

    Wyszukiwanie zwraca identyfikatory wewnetrzne (UID), a pobrany plik
    FASTA zawiera numery dostepu. Ta funkcja laczy jedno z drugim.

    Returns:
        Slownik: UID lub numer dostepu -> (numer dostepu, dlugosc).
    '''
    info = {}

    for start in range(0, len(ids), BATCH):
        chunk = ids[start:start + BATCH]
        time.sleep(DELAY)
        result = eutils('esummary', {
            'db': 'nuccore', 'id': ','.join(chunk), 'retmode': 'json'
        }, email)
        data = json.loads(result).get('result', {})

        for uid in data.get('uids', []):
            record = data[uid]
            accession = bare(record.get('accessionversion', uid))
            length = int(record.get('slen', 0))
            # Rekord zapisujemy pod obydwoma kluczami
            info[bare(uid)] = (accession, length)
            info[accession] = (accession, length)

    return info


def fetch_batch(accessions, email):
    '''Pobiera wiele sekwencji jednym zapytaniem do NCBI.

    Returns:
        Slownik: numer dostepu (bez wersji) -> sekwencja.
    '''
    sequences = {}

    for start in range(0, len(accessions), BATCH):
        chunk = accessions[start:start + BATCH]
        print(f'Pobieram {len(chunk)} sekwencji jednym zapytaniem')
        time.sleep(DELAY)
        fasta = eutils('efetch', {
            'db': 'nuccore', 'id': ','.join(chunk),
            'rettype': 'fasta', 'retmode': 'text'
        }, email)

        # Rozdzielenie zbiorczego pliku FASTA na pojedyncze sekwencje
        for record in fasta.strip().split('\n>'):
            record = record.lstrip('>')
            if not record.strip():
                continue
            lines = record.split('\n')
            sequences[bare(lines[0].split()[0])] = '\n'.join(lines[1:]).strip()

    return sequences


def read_table(path, delimiter):
    '''Wczytuje tabele i usuwa znak BOM, ktory bywa na poczatku pliku.'''
    with open(path, newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def clean(text):
    '''Usuwa biale znaki i cudzyslowy, ktorymi TEMPURA otacza czesc nazw.'''
    return text.strip().strip('"').strip()


def species_key(name):
    '''Zwraca nazwe gatunku: pierwsze dwa wyrazy, malymi literami.

    Nasza tabela zawiera pelna nazwe ze szczepem ("Methanopyrus kandleri
    AV19"), a TEMPURA sama nazwe gatunku ("Methanopyrus kandleri").
    '''
    return ' '.join(clean(name).lower().split()[:2])


def bare(accession):
    '''Usuwa numer wersji z numeru dostepu: NR_074539.1 -> NR_074539.'''
    return clean(str(accession)).split('.')[0].upper()


def index_tempura(path):
    '''Grupuje rekordy TEMPURA wedlug nazwy gatunku.'''
    index = {}
    for row in read_table(path, ','):
        index.setdefault(species_key(row[COL_SPECIES]), []).append(row)
    return index


def accession_from_tempura(index, species):
    '''Zwraca numer dostepu 16S rRNA z bazy TEMPURA albo None.'''
    matches = index.get(species_key(species))
    if not matches:
        return None

    # Jesli gatunek ma w bazie kilka szczepow, probujemy trafic w nasz
    if len(matches) > 1:
        full = clean(species).lower()
        exact = [row for row in matches
                 if clean(row[COL_STRAIN])
                 and clean(row[COL_STRAIN]).lower() in full]
        if exact:
            matches = exact

    for row in matches:
        value = clean(row[COL_16S])
        if value.upper() not in EMPTY:
            return value
    return None


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    organisms = read_table(args.input, '\t')
    if args.species_col not in organisms[0]:
        raise SystemExit(
            f'Brak kolumny "{args.species_col}" w {args.input}. '
            f'Dostepne kolumny: {", ".join(organisms[0])}')

    index = index_tempura(args.tempura)
    print(f'Organizmow w tabeli: {len(organisms)}')
    print(f'Gatunkow w bazie TEMPURA: {len(index)}\n')

    # ustalenie rekordu dla kazdego organizmu
    wanted = {}        # organizm -> (numer rekordu, zrodlo)
    missing = []

    print('--- Etap 1: ustalanie rekordow ---')
    for row in organisms:
        organism = row['organism']
        species = species_key(row[args.species_col])
        taxid = row['taxid'].strip()

        accession = accession_from_tempura(index, row[args.species_col])
        if accession:
            print(f'{organism}: {accession} (TEMPURA, "{species}")')
            wanted[organism] = (accession, 'TEMPURA')
            continue

        print(f'{organism}: brak w TEMPURA ("{species}"), szukam w NCBI')
        found = search_ncbi(taxid, species, args.email)
        if found:
            print(f'  znaleziono rekord {found}')
            wanted[organism] = (found, 'NCBI')
        else:
            print('  nie znaleziono sekwencji')
            missing.append(organism)

    # zamiana identyfikatorow na numery dostepu
    #     i sprawdzenie dlugosci rekordow 
    print('\n--- Etap 2: sprawdzanie rekordow ---')
    info = summarize([record for record, _ in wanted.values()], args.email)

    for row in organisms:
        organism = row['organism']
        if organism not in wanted:
            continue

        record, source = wanted[organism]
        accession, length = info.get(bare(record), (bare(record), 0))

        if MIN_LEN <= length <= MAX_LEN:
            wanted[organism] = (accession, source)
            continue

        print(f'{organism}: rekord {accession} ma {length} nz, szukam innego')
        species = species_key(row[args.species_col])
        found = search_ncbi(row['taxid'].strip(), species, args.email)

        if found:
            new = summarize([found], args.email)
            new_accession, new_length = new.get(bare(found), (bare(found), 0))
            print(f'  zamieniam na {new_accession} ({new_length} nz)')
            wanted[organism] = (new_accession, 'NCBI')
        else:
            print('  nie znaleziono zamiennika')
            del wanted[organism]
            missing.append(organism)

    # pobranie wszystkich sekwencji
    print('\n--- Etap 3: pobieranie sekwencji ---')
    sequences = fetch_batch(
        [accession for accession, _ in wanted.values()], args.email)

    # zapis kazdej sekwencji do osobnego pliku
    counts = {'TEMPURA': 0, 'NCBI': 0}
    for organism, (accession, source) in wanted.items():
        sequence = sequences.get(bare(accession))
        if not sequence:
            print(f'{organism}: nie pobrano sekwencji {accession}')
            missing.append(organism)
            continue

        path = os.path.join(args.outdir, f'{organism}_16sRNA.fasta')
        with open(path, 'w') as out:
            out.write(f'>{organism} {accession} {source}\n{sequence}\n')
        counts[source] += 1

    print(f'\nZapisano sekwencji: {sum(counts.values())}')
    print(f'  z bazy TEMPURA: {counts["TEMPURA"]}')
    print(f'  z bazy NCBI:    {counts["NCBI"]}')

    if missing:
        print(f'\nBrak sekwencji dla {len(missing)} organizmow: '
              + ', '.join(missing))


if __name__ == '__main__':
    main()