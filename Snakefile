
configfile: "data/config.yml"


def prepare_dir():
    import os
    import stat

    data_dir = "data"
    temp_dir = os.path.join(data_dir, "temp")
    blastdb_dir = os.path.join(temp_dir, "blastdb")
    result_dir = os.path.join(data_dir, "result")

    if not os.path.exists(temp_dir):
        os.mkdir(temp_dir)
    if not os.path.exists(blastdb_dir):
        os.mkdir(blastdb_dir)
    if not os.path.exists(result_dir):
        os.mkdir(result_dir)

    os.chmod(temp_dir, stat.S_IRWXU | stat.S_IRWXG | stat.S_IRWXO)
    os.chmod(result_dir, stat.S_IRWXU | stat.S_IRWXG | stat.S_IRWXO)


prepare_dir()


rule all:
    input:
        "data/result/syn_gene.tsv",
        "data/result/plot",
        "data/result/circos.pdf"


rule prepare_data:
    input:
        "data/gene/{spe}_gene.id",
        "data/genome/{spe}.gff3",
        "data/genome/{spe}.fa",
    output:
        "data/temp/{spe}_gene_list.tsv",
        "data/temp/{spe}_pep.fa",
        "data/temp/{spe}_chr_len.tsv",
    script:
        "script/prepare_data.py"


rule cat_gene_list:
    input:
        expand("data/temp/{spe}_gene_list.tsv", spe=config["species"]),
    output:
        "data/temp/gene_list.tsv",
    shell:
        "cat {input} >{output[0]}"


rule cat_pep:
    input:
        expand("data/temp/{spe}_pep.fa", spe=config["species"]),
    output:
        "data/temp/blastdb/pep.fa",
    shell:
        "cat {input} >{output[0]}"


rule makeblastdb:
    input:
        "data/temp/blastdb/pep.fa",
    output:
        multiext("data/temp/blastdb/pep.fa", ".phr", ".pin", ".psq")
    shell:
        "makeblastdb -in {input[0]} -dbtype prot"


rule blast:
    input:
        "data/temp/blastdb/pep.fa",
        multiext("data/temp/blastdb/pep.fa", ".phr", ".pin", ".psq")
    output:
        "data/temp/blast_output.tsv",
    threads: 
        config["blast"]["threads"]
    shell:
        "blastp -query {input[0]} -db {input[0]} -out {output[0]} -outfmt 6 "
        "-evalue {config[blast][e_value]} -num_threads {threads}"


rule get_homology:
    input:
        "data/temp/blast_output.tsv"
    output:
        "data/temp/homology.tsv"
    run:
        with open(output[0], "wt") as fout:
            with open(input[0], "rt") as fin:
                for line in fin:
                    ss = line.strip().split("\t")
                    if len(ss) != 12:
                        continue
                    if ss[0] == ss[1]:
                        continue
                    fout.write(ss[0] + "\t" + ss[1] + "\t" + ss[10] + "\n")


rule detect:
    input:
        gene_list_file="data/temp/gene_list.tsv",
        homology_file="data/temp/homology.tsv",
        chr_len_dir="data/temp",
        result_dir="data/result"
    output:
        "data/result/syn_gene.tsv",
        "data/result/syn_homo.tsv",
        "data/result/syn_matrix.tsv"
    shell:
        "script/misyn -l {input.gene_list_file} -s {input.homology_file} "
        "-c {input.chr_len_dir} -o {input.result_dir}"


rule plot_lm:
    input:
        "data/result/syn_gene.tsv",
        "data/result/syn_homo.tsv",
        "data/result/syn_matrix.tsv"
    output:
        directory("data/result/plot")
    script:
        "script/plot_lm.R"


rule circos:
    input:
        "data/result/circos_label.txt",
        "data/result/circos_link.txt",
        "data/result/circos_karyotype.txt"
    output:
        "data/result/circos.pdf"
    shell:
        "circos -conf data/result/circos.conf"

