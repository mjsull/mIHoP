from collections import defaultdict


def get_ncbi_species(gtdb_to_ncbi):
    with open(gtdb_to_ncbi, 'r') as f:
        ncbi_dict = {}
        f.readline()
        for line in f:
            gtdb, count, num_ncbi, ncbi = line.rstrip().split("\t")
            species = ncbi.split(", ")
            new_species = []
            for i in species:
                if float(i.split(" ")[-1][:-1]) * float(count) /100 > 2 or float(i.split(" ")[-1][:-1]) > 10:
                    if " ".join(i.split(" ")[:-1]) != "s__(g__)":
                        new_species.append(" ".join(i.split(" ")[:-1]))
            if new_species == []:
                ncbi_dict[gtdb] = [gtdb]
            else:
                ncbi_dict[gtdb] = new_species
    return ncbi_dict

def get_species_status(pathogen_file, commensal_file, kitome_file):
    species_status = {}
    with open(pathogen_file, 'r') as f:
        for line in f:
            if not line.rstrip() in species_status:
                species_status[line.rstrip()] = "Pathogen"
    with open(commensal_file, 'r') as f:
        for line in f:
            if not line.rstrip() in species_status:
                species_status[line.rstrip()] = "Commensal"
    with open(kitome_file, 'r') as f:
        for line in f:
            if not line.rstrip() in species_status:
                species_status[line.rstrip()] = "Kitome"
    return species_status


def write_report(bin_files, report_file, species_status, ncbi_dict, neg_control_list="auto", min_bins=5, min_neg_mult=10):
    neg_controls = []
    clin_samples = []
    full_tax = {}
    samples = []
    for bf in bin_files:
        i = os.path.basename(bf)[:-5]
        samples.append(i)
        if neg_control_list == "auto" and ("ntc" in i.lower() or "neg" in i.lower() or "-ec-" in i.lower() or "-lib-" in i.lower() or "-lc-" in i.lower()):
            neg_controls.append(i)
        else:
            clin_samples.append(i)
    species_bins_csamples = defaultdict(lambda: defaultdict(lambda: 0))
    species_bins_neg_control = defaultdict(lambda: defaultdict(lambda: 0))
    total_bins = defaultdict(lambda:0)
    for sample in samples:
        bin_file = f"bins/{sample}.bins"
        with open(bin_file, 'r') as f:
            for line in f:
                species, gtdb, count = line.rstrip().split("\t")
                full_tax[species] = gtdb
                if sample in neg_controls:
                    species_bins_neg_control[species][sample] = int(count)
                else:
                    species_bins_csamples[species][sample] = int(count)
                    total_bins[sample] += int(count)
    species_list = list(species_bins_csamples)
    species_list.sort(key=lambda x: sum(species_bins_csamples[x].values()), reverse=True)
    with open(report_file, 'w') as o:
        o.write("Species\tStatus\tfull_tax\tNCBI_pheno_sepecies")
        for sample in clin_samples:
            o.write("\t{sample}_bins\t{sample}_percent_bins\t{sample}_min_bin_QC\t{sample}_neg_ctrl_qc\t{sample}_neg_control_mult".format(sample=sample))
        for sample in neg_controls:
            o.write("\t{sample}_bins".format(sample=sample))
        o.write("\n")
        for species in species_list:
            o.write(species + "\t")
            if species in gtdb_to_ncbi:
                slist = [species] + gtdb_to_ncbi[species]
            else:
                slist = [species]
            the_status = "Unknown"
            for i, status in species_status.items():
                for j in slist:
                    if j[3:].lower() == i.lower():
                        if status == "Pathogen":
                            the_status = "Pathogen"
                        elif status == "Kitome" and the_status != "Pathogen":
                            the_status = "Kitome"
                        elif status == "Commensal" and the_status != "Kitome" and the_status != "Pathogen":
                            the_status = "Commensal"
            o.write(the_status + "\t")
            o.write(full_tax[species] + "\t")
            if species in gtdb_to_ncbi:
                o.write(",".join(gtdb_to_ncbi[species]) + "\t")
            else:
                o.write(species + "\t")
            for sample in clin_samples:
                o.write(str(species_bins_csamples[species][sample]) + "\t")
                if total_bins[sample] > 0:
                    o.write(str(species_bins_csamples[species][sample]/total_bins[sample]) + "\t")
                else:
                    o.write("0\t")
                if species_bins_csamples[species][sample] >= min_bins:
                    o.write("Pass\t")
                else:
                    o.write("Fail\t")
                if species in species_bins_neg_control:
                    neg_mult = species_bins_csamples[species][sample] / max(species_bins_neg_control[species].values())
                    if neg_mult > min_neg_mult:
                        o.write("Pass\t")
                    else:
                        o.write("Fail\t")
                    o.write("{}\t".format(neg_mult))
                else:
                    o.write("Pass\tinf\t")
            for sample in neg_controls:
                o.write(str(species_bins_neg_control[species][sample]))
                if sample != neg_controls[-1]:
                    o.write("\t")
            o.write("\n")


import os

binfile_list = snakemake.input.bins
report = snakemake.output.report
workflow_dir = snakemake.params.repo_dir
gtdb_to_ncbi = os.path.join(workflow_dir, "data", "gtdb_to_ncbi.tsv")
pathogen_file = os.path.join(workflow_dir, "data", "pathogen.list")
commensal_file = os.path.join(workflow_dir, "data", "common_commensals.list")
kitome_file = os.path.join(workflow_dir, "data", "kitome.list")






species_status = get_species_status(pathogen_file, commensal_file, kitome_file)
ncbi_dict = get_ncbi_species(gtdb_to_ncbi)
write_report(binfile_list, report, species_status, ncbi_dict)