# ustalenie configfile
configfile:
    'config.yml'#--configfile nazwa_pliku


rule all:
    input:
        # Output dla całego proteomu
        "output/results/global_proteome_model.tsv",
        "output/results/global_proteome_temperatures.png",
        # Output dla modelu na białkach sklastrowanych za pomocą mmseqs2
        "output/results/clustered_proteins_model.tsv",
        "output/results/clustered_proteins_model.png",
        # Output dla grupowania białek ze względu na to jak dobrze model radził sobie na ich podstawie z przewidywaniami temperatury
        "output/results/influential_protein_groups.tsv",
        "output/results/protein_clustering_influence.png",
        # Output dla drzew filogenetycznych
        'output/results/tree_16sRNA.nwk',
        'output/results/tree_16sRNA.png'


import pandas as pd

# importowanie pliku z metadanymi zdefiniowanego w config.yml (bacteria.tsv)
df_meta = pd.read_csv(config["metadata_file"], sep="\t")
# koluna "organism" zawiera pierwszą literę nazwy rodzaju i drugi człon nazwy gatunku - jest używana do identyfikowania gatunków bakterii
organism_ids = df_meta[config["org_col"]].astype(str).tolist()
acc_ids = df_meta[config["acc_col"]].astype(str).tolist()


rule download_proteomes:
    output:
        "output/proteomes/{acc_id}.fasta"
    log:
        "log/download/{acc_id}.log"
    params:
    # dodawanie parametrów do ponownego pobierania, gdyby dla danego acc_id wystąpił za pierwszym razem błąd
        retries = 3,
        delay = 10
    shell:
        """
        mkdir -p output/proteomes log/download
        curl -fsSL -G "https://rest.uniprot.org/uniprotkb/stream" \
            --data-urlencode "query=proteome:{wildcards.acc_id}" \
            --data-urlencode "format=fasta" \
            --data-urlencode "compressed=true" \
            --retry {params.retries} \
            --retry-delay {params.delay} \
            -o {output}.gz 2> {log}
        gunzip -f {output}.gz >> {log} 2>&1
        """


# Sprawdzenie składu aminokwasowego proteomów i złożenie danych
# dodatkowo dopisuje do fasta numery accession z uniprot
rule compose_proteome_aa:
    input:
        fastas=expand(rules.download_proteomes.output, acc_id=acc_ids),
        metadata=config["metadata_file"]
    output:
        composed_aa="output/work/composed_proteome_aa.tsv",
        tagged_faa="output/work/all_tagged_proteins.fasta"
    params:
        acc_col=config["acc_col"],
        temp_col=config["temp_col"]
    log:
        "log/compose_proteome_aa.log"
    shell:
        """
        mkdir -p output/work
        python scripts/compose_proteomes.py \
            --meta {input.metadata} \
            --proteome-dir output/proteomes \
            --acc-col {params.acc_col} \
            --temp-col {params.temp_col} \
            --out-aa {output.composed_aa} \
            --out-tagged-faa {output.tagged_faa} \
            >> {log} 2>&1
        """


# Budowa modelu przewidującego temperaturę na podstawie składu aminokwasowego (cały proteom)
rule global_temperature_model:
    conda:
        'envs/model-env.yml'
    input:
        rules.compose_proteome_aa.output.composed_aa
    output:
        global_tsv="output/results/global_proteome_model.tsv",
        model_json="output/work/global_model_params.json"
    params:
        test_size=config["test_size"],
        seed=config["random_seed"],
        use_paper_formula=config["use_paper_formula"]
    log:
        "log/global_temperature_model.log"
    shell:
        """
        python scripts/global_model.py \
            --input {input} \
            --test-size {params.test_size} \
            --seed {params.seed} \
            --use-paper-formula {params.use_paper_formula} \
            --out-tsv {output.global_tsv} \
            --out-json {output.model_json} \
            >> {log} 2>&1
        """


# Grupowanie białek (MMseqs2)
rule mmseqs_cluster:
    conda:
        'envs/mmseqs-env.yml'
    input:
        rules.compose_proteome_aa.output.tagged_faa
    output:
        cluster_tsv="output/mmseqs/clusters_cluster.tsv",
        rep_faa="output/mmseqs/clusters_rep_seq.fasta"
    params:
        prefix="output/mmseqs/clusters",
        tmp_dir="output/mmseqs/tmp",
        min_seq_id=config["mmseqs_min_seq_id"],
        cov=config["mmseqs_cov"],
        threads=config["mmseqs_threads"]
    log:
        "log/mmseqs_cluster.log"
    shell:
        """
        echo $PATH
        conda info --envs
        mkdir -p output/mmseqs
        rm -rf {params.tmp_dir}
        mmseqs easy-cluster \
            {input} \
            {params.prefix} \
            {params.tmp_dir} \
            --min-seq-id {params.min_seq_id} \
            -c {params.cov} \
            --threads {params.threads} \
            >> {log} 2>&1
        """


# Skład AA i model dla białek/klastrów + identyfikacja grup o największym wpływie
rule temperature_clusters:
    conda:
        'envs/model-env.yml'
    input:
        meta=config["metadata_file"],
        tagged_faa=rules.compose_proteome_aa.output.tagged_faa,
        cluster_tsv=rules.mmseqs_cluster.output.cluster_tsv,
        rep_faa=rules.mmseqs_cluster.output.rep_faa,
        global_json=rules.global_temperature_model.output.model_json
    output:
        clustered_model_tsv="output/results/clustered_proteins_model.tsv",
        influential_tsv="output/results/influential_protein_groups.tsv",
        per_protein_tsv="output/work/per_protein_ivywrel.tsv"
    params:
        acc_col=config["acc_col"],
        temp_col=config["temp_col"],
        test_size=config["test_size"],
        seed=config["random_seed"],
        min_species=config["min_species_per_cluster"],
        top_n=config["top_n_influential"],
        use_paper_formula=config["use_paper_formula"]
    log:
        "log/temperature_clusters.log"
    shell:
        """
        python scripts/protein_clusters_influence.py \
            --meta {input.meta} \
            --acc-col {params.acc_col} \
            --temp-col {params.temp_col} \
            --faa {input.tagged_faa} \
            --clusters {input.cluster_tsv} \
            --rep-faa {input.rep_faa} \
            --global-json {input.global_json} \
            --test-size {params.test_size} \
            --seed {params.seed} \
            --min-species {params.min_species} \
            --top-n {params.top_n} \
            --use-paper-formula {params.use_paper_formula} \
            --out-clustered {output.clustered_model_tsv} \
            --out-influential {output.influential_tsv} \
            --out-proteins {output.per_protein_tsv} \
            >> {log} 2>&1
        """


# Generowanie obrazków końcowych
rule make_final_plots:
    conda:
        'envs/make-plots.yml'
    input:
        global_tsv=rules.global_temperature_model.output.global_tsv,
        model_json=rules.global_temperature_model.output.model_json,
        clustered_tsv=rules.temperature_clusters.output.clustered_model_tsv,
        influential_tsv=rules.temperature_clusters.output.influential_tsv
    output:
        plot_global="output/results/global_proteome_temperatures.png",
        plot_clustered="output/results/clustered_proteins_model.png",
        plot_clustering_inf="output/results/protein_clustering_influence.png"
    log:
        "log/make_final_plots.log"
    shell:
        """
        python scripts/make_outputs.py \
            --global-tsv {input.global_tsv} \
            --global-json {input.model_json} \
            --clustered-tsv {input.clustered_tsv} \
            --influential-tsv {input.influential_tsv} \
            --out-global-plot {output.plot_global} \
            --out-clustered-plot {output.plot_clustered} \
            --out-clustering-plot {output.plot_clustering_inf} \
            >> {log} 2>&1
        """
        

# Poniżej znajduje się część potoku do robienia drzew filogenetycznych

import csv

organisms = []
with open(config["metadata_file"]) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        organisms.append(row[config["org_col"]])


rule download_16:
    input:
        table=config["metadata_file"],
        tempura=config["tempura_file"]
    output:
        expand('output/work/16s/{organism}_16sRNA.fasta', organism=organisms)
    params:
        outdir='output/work/16s',
    log:
        'log/download_16.log'
    shell:
        '''
        python scripts/download_16sRNA.py --input {input.table} \
                                          --tempura {input.tempura} \
                                          --outdir {params.outdir} \
                                          > {log} 2>&1
        '''


# Polaczenie wszystkich sekwencji w jeden plik FASTA
rule merge_16:
    input:
        rules.download_16.output
    output:
        'output/work/16s_all.fasta'
    log:
        'log/merge_16.log'
    shell:
        'cat {input} > {output} 2> {log}'


# Dopasowanie wielosekwencyjne (MSA) programem MAFFT, bo Sekwencje 16S maja rozne dlugosci

rule align:
    conda:
        'envs/powb-tree.yml'
    input:
        rules.merge_16.output
    output:
        'output/work/16s_aligned.fasta'
    log:
        'log/align.log'
    shell:
        'mafft --auto {input} > {output} 2> {log}'


# Budowa drzewa metoda przylaczania sasiada i jego wizualizacja
rule build_tree:
    conda:
        'envs/powb-python.yml'
    input:
        table=config["metadata_file"],
        seqs=rules.align.output
    output:
        tree='output/results/tree_16sRNA.nwk',
        vis='output/results/tree_16sRNA.png'
    log:
        'log/build_tree.log'
    shell:
        '''
        python scripts/build_tree.py --table {input.table} \
                                     --seqs {input.seqs} \
                                     --outtree {output.tree} \
                                     --outvis {output.vis} \
                                     > {log} 2>&1
        '''
