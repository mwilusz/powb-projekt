# Temperatura wzrostu bakterii i archeonów a skład aminokwasowy białek

## Opis projektu i cel naukowy

Potok Snakemake pozwala sprawdzić, jak dokładnie można przewidzieć optymalną temperaturę wzrostu organizmu na podstawie składu aminokwasowego całego proteomu lub wybranej grupy podobnych białek. Dołączone dane obejmują 50 organizmów, w tym 30 bakterii i 20 archeonów.

Predyktorem jest `F_IVYWREL`, czyli łączny udział reszt I, V, Y, W, R, E i L wśród wszystkich reszt 20 kanonicznych aminokwasów. Wartość ta jest ułamkiem z zakresu od 0 do 1. Przy łączeniu sekwencji dłuższe białka mają proporcjonalnie większy udział w wyniku.

Niezależna część potoku przedstawia temperatury wzrostu na drzewie filogenetycznym zbudowanym z sekwencji 16S rRNA. Drzewo służy do wizualnego porównania organizmów i nie wchodzi do modeli regresji.

## Struktura repozytorium

Poniższy schemat obejmuje kod, dane oraz katalogi tworzone podczas obliczeń. Część plików pośrednich powstaje dopiero przy uruchomieniu odpowiednich reguł.

```text
.
├── Snakefile                     # reguły Snakemake i ich zależności
├── config.yml                    # konfiguracja potoku
├── README.md
├── input/
│   ├── bacteria.tsv
│   └── tempura_dataset.csv
├── envs/                         # definicje środowisk Conda
├── scripts/
│   ├── compose_proteomes.py
│   ├── global_model.py
│   ├── protein_clusters_influence.py
│   ├── make_outputs.py
│   ├── download_16sRNA.py
│   └── build_tree.py
├── log/                          # dzienniki poszczególnych reguł
├── output/
│   ├── proteomes/                # proteomy z UniProtKB
│   ├── mmseqs/                   # wyniki grupowania białek
│   ├── work/                     # dane pośrednie
│   └── results/                  # wyniki końcowe
└── .snakemake/                   # środowiska, metadane i dzienniki Snakemake
```

## Wymagania i instalacja zależności

Potok korzysta z powłoki i narzędzi systemu Linux, w tym `mkdir`, `cat`, `rm`, `curl` i `gunzip`. Potrzebne są Conda oraz dostęp do internetu do instalacji pakietów i pobierania danych z UniProtKB i NCBI. Dołączone dzienniki Snakemake pochodzą z systemu Linux w WSL2 i wskazują wersję Snakemake 9.27.1.

Przykład utworzenia środowiska głównego w terminalu z dostępną komendą `conda`:

```bash
conda create -n powb -c conda-forge -c bioconda snakemake pandas curl gzip
conda activate powb
```

`Snakefile` importuje `pandas` już podczas wczytywania metadanych. Reguły `compose_proteome_aa` i `download_16` uruchamiają skrypty w środowisku głównym. Pozostałe zależności Snakemake instaluje na podstawie poniższych plików przy uruchomieniu z opcją `--sdm conda`.

| Plik | Pakiety zadeklarowane w pliku | Reguły |
|---|---|---|
| `envs/model-env.yml` | `scikit-learn`, `pandas` | `global_temperature_model`, `temperature_clusters` |
| `envs/mmseqs-env.yml` | `mmseqs2` | `mmseqs_cluster` |
| `envs/make-plots.yml` | `matplotlib`, `numpy`, `pandas` | `make_final_plots` |
| `envs/powb-tree.yml` | `mafft` | `align` |
| `envs/powb-python.yml` | `python=3.12.*`, `polars`, `biopython`, `toytree`, `toyplot` | `build_tree` |

Skrypty modeli importują także NumPy, instalowane jako zależność pakietów środowiska. Plik `envs/ncbi-env.yml` zawiera `ncbi-datasets-cli`, ale żadna reguła go nie używa. Skrypt pobierający sekwencje 16S korzysta z NCBI E-utilities przez bibliotekę standardową Pythona.

## Dane wejściowe

### Metadane organizmów — `input/bacteria.tsv`

Plik z nagłówkiem i kolumnami rozdzielonymi tabulatorami. Każdy wiersz opisuje jeden organizm.

| Kolumna | Przykład z pierwszego wiersza | Zastosowanie |
|---|---|---|
| `organism` | `parcticus` | Unikatowy skrót używany w nazwie pliku FASTA i jako etykieta na drzewie |
| `species` | `Psychrobacter arcticus 273-4` | Nazwa gatunku ze szczepem, używana do wyszukiwania rekordu 16S |
| `domain` | `Bacteria` | Informacja o domenie, niewykorzystywana w obliczeniach |
| `taxid` | `259536` | Identyfikator taksonomiczny do wyszukiwania w NCBI |
| `proteome` | `UP000000546` | Identyfikator proteomu UniProt, używany również do przypisywania białek do organizmów |
| `temperature` | `22` | Liczbowa temperatura wzrostu w °C, wykorzystywana w modelach i na wykresie drzewa |

Zachowaj unikatowe identyfikatory proteomów. Skrypt analizy klastrów zlicza organizmy według identyfikatorów proteomów. Dla pełnego potoku zachowaj nazwy `organism`, `species`, `taxid` i `temperature`, ponieważ skrypty części filogenetycznej odwołują się do nich bezpośrednio lub przez domyślne argumenty.

### Baza TEMPURA — `input/tempura_dataset.csv`

Plik CSV z separatorem przecinkowym. Skrypt odczytuje `genus_and_species`, `strain` oraz `16S_accssion` (pisownia zgodna z nagłówkiem). Przy wielu dopasowaniach gatunku próbuje rozpoznać szczep. Kolumny temperatur z TEMPURA nie są używane do uczenia modeli. Pliki FASTA potok pobiera samodzielnie.

## Konfiguracja

`Snakefile` domyślnie wczytuje [config.yml](config.yml).

| Parametr | Wartość w repozytorium | Znaczenie |
|---|---|---|
| `metadata_file` | `input/bacteria.tsv` | Ścieżka do tabeli organizmów |
| `tempura_file` | `input/tempura_dataset.csv` | Ścieżka do bazy TEMPURA |
| `org_col` | `organism` | Kolumna, z której Snakemake wyznacza nazwy plików 16S |
| `acc_col` | `proteome` | Kolumna identyfikatorów proteomów |
| `temp_col` | `temperature` | Kolumna temperatur dla analizy białek |
| `test_size` | `0.5` | Ułamek obserwacji przeznaczony do testowania |
| `random_seed` | `42` | Ziarno losowego podziału danych w obu analizach białek |
| `use_paper_formula` | `false` | `false` dopasowuje prostą do danych treningowych, `true` stosuje wzór `T = 937 × F_IVYWREL − 335` |
| `mmseqs_min_seq_id` | `0.3` | Minimalna identyczność sekwencji w MMseqs2 (`--min-seq-id`) |
| `mmseqs_cov` | `0.7` | Próg pokrycia dopasowania w MMseqs2 (`-c`) |
| `mmseqs_threads` | `4` | Liczba wątków przekazywana bezpośrednio do MMseqs2 (`--threads`) |
| `min_species_per_cluster` | `8` | Minimalna łączna liczba różnych proteomów w analizowanym klastrze |
| `top_n_influential` | `15` | Maksymalna liczba klastrów w rankingu według `influence_score` |

Zakomentowane wpisy `min_train_species` i `min_test_species` nie są odczytywane przez potok. Skrypt wymaga co najmniej dwóch proteomów treningowych i dwóch testowych w każdym ocenianym klastrze.

## Uruchomienie potoku

Wykonaj polecenia w katalogu zawierającym `Snakefile`, po aktywowaniu środowiska głównego. Najpierw sprawdź plan zadań bez wykonywania obliczeń.

```bash
snakemake --cores 8 --sdm conda --dry-run
```

Aby uzyskać wszystkie wyniki zdefiniowane w regule `all`, uruchom:

```bash
snakemake --cores 8 --sdm conda
```

Możesz też wskazać wybrany cel, np. wizualizację drzewa wraz z wymaganymi etapami poprzedzającymi.

```bash
snakemake --cores 8 --sdm conda output/results/tree_16sRNA.png
```

Repozytorium zawiera już wyniki końcowe. Snakemake może uznać je za aktualne i pominąć część zadań. Aby przeliczyć całość, użyj poniższego polecenia. **Spowoduje ono ponowne pobranie danych i nadpisanie wyników.**

```bash
snakemake --cores 8 --sdm conda --forceall
```

Dostosuj `--cores` do dostępnych zasobów. Reguła `mmseqs_cluster` przekazuje `mmseqs_threads` jako parametr polecenia i nie deklaruje dyrektywy `threads` w Snakemake. W razie błędu sprawdź dziennik odpowiedniej reguły w `log/`. Dla każdego organizmu Snakemake oczekuje osobnego pliku 16S. Brakujące rekordy można sprawdzić w `log/download_16.log`.

## Etapy potoku bioinformatycznego

### Analiza proteomów

1. **Pobieranie proteomów** (`download_proteomes`). Program `curl` pobiera skompresowane sekwencje FASTA z UniProtKB według identyfikatora proteomu. Program `gunzip` rozpakowuje pliki.
2. **Obliczanie składu aminokwasowego** (`compose_proteome_aa`). Skrypt zlicza białka i kanoniczne reszty, oblicza udziały poszczególnych aminokwasów oraz `F_IVYWREL`. W zbiorczym FASTA dodaje do każdego nagłówka prefiks `{acc_id}|`.
3. **Model globalny** (`global_temperature_model`). Skrypt dzieli proteomy na zbiory `train` i `test`, wyznacza przewidywania liniowe i błędy bezwzględne. Na zbiorze testowym oblicza pierwiastek błędu średniokwadratowego (RMSE w °C) i współczynnik korelacji Pearsona (R).
4. **Grupowanie białek** (`mmseqs_cluster`). Polecenie `mmseqs easy-cluster` grupuje sekwencje ze zbiorczego FASTA i wyznacza reprezentantów klastrów. Ten etap może przebiegać niezależnie od dopasowania modelu globalnego.
5. **Ocena klastrów** (`temperature_clusters`). Skrypt stosuje model globalny do pojedynczych białek. Następnie dla każdej pary klaster–proteom oblicza wspólne `F_IVYWREL` ze wszystkich należących do niej sekwencji. Odtwarza podział treningowy i testowy, stosuje progi liczebności i ocenia osobny model dla każdego zakwalifikowanego klastra. Przy dopasowywaniu prostej pomija klastry o zerowym odchyleniu standardowym predyktora w zbiorze treningowym.
6. **Wizualizacja** (`make_final_plots`). Skrypt tworzy trzy wykresy na podstawie tabel wynikowych oraz parametrów modelu globalnego.

### Analiza filogenetyczna

1. **Wybór i pobranie sekwencji** (`download_16`). Skrypt szuka numeru dostępu w TEMPURA. Jeśli go brakuje lub długość rekordu nie mieści się w zakresie 1000–2500 nukleotydów, szuka rekordu w NCBI. Sekwencje pobiera z NCBI również dla numerów znalezionych w TEMPURA.
2. **Łączenie i dopasowanie** (`merge_16`, `align`). Program `cat` łączy pliki FASTA, a `mafft --auto` wykonuje dopasowanie wielosekwencyjne.
3. **Rekonstrukcja drzewa** (`build_tree`). Biopython oblicza macierz odległości za pomocą `DistanceCalculator('identity')` i buduje drzewo metodą przyłączania sąsiadów (neighbor joining). Skrypt zapisuje drzewo w formacie Newick i tworzy wizualizację z temperaturami wzrostu za pomocą Toytree i Toyplot.

## Pliki wynikowe

### Wyniki końcowe w `output/results/`

| Plik | Zawartość |
|---|---|
| `global_proteome_model.tsv` | Identyfikator proteomu, podział danych, temperatura obserwowana, `F_IVYWREL`, przewidywana temperatura i błąd bezwzględny |
| `global_proteome_temperatures.png` | Temperatury obserwowane i przewidywane z rozróżnieniem zbiorów treningowego i testowego |
| `clustered_proteins_model.tsv` | Reprezentanci klastrów, opisy, liczebności, średnie udziały IVYWREL i miary jakości modeli, uporządkowane według rosnącego RMSE, a przy remisie według malejącego R |
| `clustered_proteins_model.png` | Testowy RMSE względem średniego `F_IVYWREL`, z kolorem oznaczającym R i linią odniesienia dla modelu globalnego |
| `influential_protein_groups.tsv` | Klastry o najwyższych wartościach `influence_score`, w kolejności malejącej |
| `protein_clustering_influence.png` | Liczba białek i liczba organizmów w klastrach z oznaczeniem wyniku `influence_score` i wyróżnieniem czołowych klastrów |
| `tree_16sRNA.nwk` | Drzewo filogenetyczne w formacie Newick |
| `tree_16sRNA.png` | Drzewo ze słupkami przedstawiającymi temperatury wzrostu |

### Interpretacja rankingu klastrów

```text
error_reduction_vs_global_C = RMSE modelu globalnego − test_RMSE_C klastra
influence_score = error_reduction_vs_global_C × max(test_R, 0)
```

Model globalny jest oceniany na całym zbiorze testowym, a model klastra tylko na organizmach testowych reprezentowanych w tym klastrze. Porównując wyniki, sprawdź więc także `n_test_species`. Przy dwóch obserwacjach i zmienności obu wartości korelacja ma zawsze wartość bezwzględną równą 1. Wysoka pozycja w rankingu nie dowodzi przyczynowego wpływu białek na temperaturę wzrostu.

### Najważniejsze pliki pośrednie

| Ścieżka względem `output/` | Zawartość |
|---|---|
| `proteomes/{acc_id}.fasta` | Sekwencje białek jednego proteomu |
| `work/composed_proteome_aa.tsv` | Liczby białek i reszt, skład aminokwasowy, `F_IVYWREL` i temperatura każdego proteomu |
| `work/all_tagged_proteins.fasta` | Połączone sekwencje z identyfikatorami proteomów |
| `work/global_model_params.json` | Parametry `slope`, `intercept` oraz miary `test_RMSE_C` i `test_R` |
| `mmseqs/clusters_cluster.tsv` | Pary identyfikatorów reprezentanta i członka klastra |
| `mmseqs/clusters_rep_seq.fasta` | Sekwencje reprezentantów |
| `work/per_protein_ivywrel.tsv` | Identyfikatory białka, proteomu i klastra, długość, `F_IVYWREL`, temperatura obserwowana i przewidywanie z pojedynczego białka |
| `work/16s/{organism}_16sRNA.fasta` | Sekwencja 16S dla danego organizmu |
| `work/16s_all.fasta` | Połączone sekwencje 16S |
| `work/16s_aligned.fasta` | Dopasowanie wielosekwencyjne użyte do budowy drzewa |
