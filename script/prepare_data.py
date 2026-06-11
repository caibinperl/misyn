import util

gene_id_file = snakemake.input[0]
gff_file = snakemake.input[1]
genome_file = snakemake.input[2]

gene_list_file = snakemake.output[0]
pep_file = snakemake.output[1]
chr_len_file = snakemake.output[2]

flank_gene_num = snakemake.config["flank_gene_num"]
spe = snakemake.wildcards["spe"]

flank_genes = util.get_flank_genes(spe, gene_id_file, gff_file, 
    flank_gene_num)
with open(gene_list_file, "wt") as fout:
    for gene in flank_genes:
        fam_gene_id, gene_id, spe, chr_id, start, end, strand = gene
        fout.write(f"{fam_gene_id}\t{gene_id}\t{spe}\t{chr_id}\t{start}\t{end}\t{strand}\n")

prot_records = util.ex_pep(flank_genes, gff_file, genome_file)
with open(pep_file, "wt") as fout:
    for prot_record in prot_records:
        fout.write(">" + prot_record.id + "\n")
        fout.write(str(prot_record.seq) + "\n")

chr2len = util.get_chr_len(genome_file)
with open(chr_len_file, "wt") as fout:
    for chr_id in sorted(chr2len.keys()):
        chr_len = chr2len[chr_id]
        fout.write(f"{chr_id}\t{chr_len}\n")
