import glob
import os
import random
import re
import subprocess
import time
import gzip
import shutil
import pandas as pd
from Bio import Entrez


'''this pipeline is made for paired end data, ideally Illumina. I recognize the limitations this places on analysis'''

# Configure NCBI Entrez
Entrez.email = "msteiling@luc.edu" #replace this with your email

# ==============================================================================
# CONFIGURATION ZONE - Update various parameters here
# ==============================================================================
organism = "Neisseria_gonorrhoeae" # Add the organism you are querying for file names, I recommend no gaps
infile = "Neisseria_gonorrhoeae_testing_data.tsv" # Infile name, formatted as tsv

# Directory Outputs
outfile_for_genomes = "testing_genomes" 
outfile_for_fastq = "./fastq_data"
OUTPUT_FOLDER = "./results"
output_csv="Neisseria_gonorrhoeae_benchmark_summary_dec6.csv"

# Filtering Thresholds & Settings
contamination_threshold = 5.0 #this number can be adjusted to allow for more or less contamination 
sequencing_tech = "Illumina HiSeq" # Matches 'Assembly Sequencing Tech' column, should name of this column change in the .tsv, update
CONDA_ENV = "ANI_conda_environment" # Conda environment containing all required tools 
max_samples = 10

# Tool Settings
SUBSAMPLES = 10 #this controls the number of subsamples, high numbers will take longer
NO_READS_IN_SUBSAMPLE = 100000 # Placeholder, overwritten dynamically by 20x calculation
THREADS = "15" #update number of used threads here
RANDOM_SEED = 1 # Set random seed so the same area of genome is grabbed 
NCBI_GENOME_SECTION = "bacteria" #what section of ncbi we take genomes from 
# ==============================================================================


def run_command(cmd_str_or_list):
    """Executes a command directly or wrapped inside 'conda run' if CONDA_ENV is set."""
    if CONDA_ENV:
        if isinstance(cmd_str_or_list, list):
            cmd = ["conda", "run", "-n", CONDA_ENV] + cmd_str_or_list
            subprocess.run(cmd, check=True)
        else:
            cmd = f"conda run -n {CONDA_ENV} {cmd_str_or_list}"
            subprocess.run(cmd, shell=True, check=True)
    else:
        if isinstance(cmd_str_or_list, list):
            subprocess.run(cmd_str_or_list, check=True)
        else:
            subprocess.run(cmd_str_or_list, shell=True, check=True)


def count_reads(fastq_path):
    """Calculates total reads in a FASTQ file (4 lines per read)."""
    line_count = 0
    with open(fastq_path, "r") as f:
        for _ in f:
            line_count += 1
    return line_count // 4


def init_folders(output_folder, sample_no):
    """Creates directory tree for subsamples, trimmed outputs, and assemblies."""
    ss_dir = os.path.join(output_folder, sample_no, "ss")
    trim_dir = os.path.join(output_folder, sample_no, "trim_ss")
    assemble_dir = os.path.join(output_folder, sample_no, "assemble")

    os.makedirs(ss_dir, exist_ok=True)
    os.makedirs(trim_dir, exist_ok=True)
    os.makedirs(assemble_dir, exist_ok=True)

    return ss_dir, trim_dir, assemble_dir


# --- PIPELINE STEP 1: DOWNLOAD GENOMES ---
def download_via_ncbi_genome_download(acc_file, out_dir):
    cmd = f"ncbi-genome-download --section refseq --assembly-accessions {acc_file} --formats fasta,gff --output-folder {out_dir} {NCBI_GENOME_SECTION}"
    print("=== Executing ncbi-genome-download ===")
    run_command(cmd)
    
    gz_files = glob.glob(os.path.join(out_dir, "**", "*.fna.gz"), recursive=True) + \
               glob.glob(os.path.join(out_dir, "**", "*.fasta.gz"), recursive=True)
               
    for gz_file in gz_files:
        output_file = gz_file[:-3]
        if not os.path.exists(output_file):
            print(f"Decompressing: {os.path.basename(gz_file)}")
            with gzip.open(gz_file, 'rb') as f_in, open(output_file, 'wb') as f_out:
                shutil.copyfileobj(f_in, f_out)
                
    print(f"Genomes saved in directory: {out_dir}\n")


def calculate_target_reads_for_20x(genomes_dir, sample_fastq_path):
    """
    Scans downloaded genome fasta files, calculates average genome length,
    and determines required reads per file for 20x coverage.
    """
    print("=== Calculating 20x Coverage Target based on Downloaded Genomes ===")
    
    fasta_files = [f for f in glob.glob(os.path.join(genomes_dir, "**", "*.fna"), recursive=True) + \
                   glob.glob(os.path.join(genomes_dir, "**", "*.fasta"), recursive=True) if os.path.getsize(f) > 0]
    
    if not fasta_files:
        print("Warning: No genome FASTA files found.")
        return NO_READS_IN_SUBSAMPLE

    genome_lengths = []
    for fasta in fasta_files: 
        current_len = 0
        with open(fasta, "r") as f:
            for line in f:
                if not line.startswith(">"):
                    current_len += len(line.strip())
        if current_len > 0:
            genome_lengths.append(current_len)

    if not genome_lengths:
        return NO_READS_IN_SUBSAMPLE 

    avg_genome_length = sum(genome_lengths) / len(genome_lengths)
    
    read_lengths = [] 
    with open(sample_fastq_path, "r") as f:
        for i, line in enumerate(f):
            if i % 4 == 1:
                read_lengths.append(len(line.strip()))
            if len(read_lengths) >= 100:
                break
                
    avg_read_length = sum(read_lengths) / len(read_lengths) if read_lengths else 150

    target_total_bases = avg_genome_length * 20
    target_reads_per_file = int((target_total_bases / 2) / avg_read_length)

    print(f"  - Analyzed {len(genome_lengths)} reference genomes.")
    print(f"  - Average Genome Length: {avg_genome_length:,.0f} bp")
    print(f"  - Calculated Reads per FASTQ file for 20x: {target_reads_per_file:,} reads\n")
    
    return target_reads_per_file


# --- PIPELINE STEP 2: FETCH FASTQS VIA SRA ---
def download_fastqs_from_biosamples(filtered_df, out_dir):
    os.makedirs(out_dir, exist_ok=True)

    biosamples = filtered_df["Assembly BioSample Accession"].dropna().unique().tolist()
    assembly_accessions = filtered_df["Assembly Accession"].dropna().unique().tolist()
    
    queries = list(set(biosamples + assembly_accessions))
    print(f"=== Fetching SRA Run IDs for {len(queries)} target identifiers ===")

    srr_runs = set() 
    for q in queries:
        query_term = f'"{q}"'
        print(f"Searching SRA for: {q}...")
        try:
            handle = Entrez.esearch(db="sra", term=query_term, retmax=20)
            record = Entrez.read(handle)
            handle.close()

            id_list = record.get("IdList", [])
            print(f"  -> Found SRA internal IDs: {id_list}")
            
            if id_list:
                sum_handle = Entrez.esummary(db="sra", id=",".join(id_list))
                sum_bytes = sum_handle.read()
                sum_handle.close() 

                sum_text = sum_bytes.decode('utf-8', errors='ignore')
                found_runs = re.findall(r'\b([SED]RR\d+)\b', sum_text)
                print(f"  -> Found Run accession(s): {found_runs}")
                for r in found_runs:
                    srr_runs.add(r)
            time.sleep(0.3)
        except Exception as e:
            print(f"Error finding SRA run for {q}: {e}")

    srr_list = list(srr_runs)
    if not srr_list:
        print("\n[WARNING]: No SRA run IDs were found for the queried identifiers.")
        return

    print(f"=== Executing fasterq-dump for {len(srr_list)} unique runs ===")
    for srr in srr_list:
        print(f"Downloading FASTQ for {srr}...")
        cmd = f"fasterq-dump --split-files --outdir {out_dir} {srr}"
        run_command(cmd)
        
# --- PIPELINE STEP 3: SUBSAMPLE, TRIM, AND ASSEMBLE ---
def subsample_trim_assemble_paired_end(
    data_folder, output_folder, subsamples, no_reads_in_subsample
):
    all_fastqs = sorted(glob.glob(os.path.join(data_folder, "*.fastq")))
    if not all_fastqs:
        print(f"No FASTQ files found in {data_folder}!")
        return
 
    sample_pairs = {}
    for filepath in all_fastqs:
        filename = os.path.basename(filepath)
        base_name = filename.split(".")[0]
        if base_name.endswith("_1"):
            sample_id = base_name[:-2]
            sample_pairs.setdefault(sample_id, {})["R1"] = filepath
        elif base_name.endswith("_2"):
            sample_id = base_name[:-2]
            sample_pairs.setdefault(sample_id, {})["R2"] = filepath

    valid_pairs = []
    for sample_id, reads in sample_pairs.items():
        if "R1" in reads and "R2" in reads:
            valid_pairs.append((sample_id, reads["R1"], reads["R2"]))

    print(f"=== Successfully validated {len(valid_pairs)} paired-end samples ===")

    for sample_no, fastq1_path, fastq2_path in valid_pairs:
        ss_dir, trim_dir, assemble_dir = init_folders(output_folder, sample_no)
        no_reads_in_sample = count_reads(fastq1_path)
        reads_to_take = min(no_reads_in_subsample, no_reads_in_sample)

        random.seed(RANDOM_SEED)
        random_seeds = random.sample(range(0, no_reads_in_sample), min(subsamples, no_reads_in_sample)) 
 
        for index, seed in enumerate(random_seeds):
            print(f"\n=== Sample {sample_no} | Subsample Run {index+1}/{len(random_seeds)} (Seed: {seed}) ===")
            
            ss_f1 = os.path.join(ss_dir, f"{sample_no}_1_ss{index}.fastq")
            ss_f2 = os.path.join(ss_dir, f"{sample_no}_2_ss{index}.fastq")

            run_command(f"seqtk sample -s{seed} {fastq1_path} {reads_to_take} > {ss_f1}")
            run_command(f"seqtk sample -s{seed} {fastq2_path} {reads_to_take} > {ss_f2}")

            trim_f1 = os.path.join(trim_dir, f"{sample_no}_1_ss{index}_trim.fastq")
            trim_f2 = os.path.join(trim_dir, f"{sample_no}_2_ss{index}_trim.fastq")
            stats_file = os.path.join(trim_dir, f"{sample_no}_ss{index}_trim.stats")

            bbduk_cmd = [
                "bbduk.sh", "-Xmx1G", "overwrite=t",
                f"in1={ss_f1}", f"in2={ss_f2}",
                f"out1={trim_f1}", f"out2={trim_f2}",
                "qtrim=rl", "trimq=20", "ftl=15", "ftr=135",
                "maq=20", "maxns=0", f"stats={stats_file}",
                "statscolumns=5", f"threads={THREADS}",
            ]
            run_command(bbduk_cmd)

            sample_assembly_out = os.path.join(assemble_dir, f"{sample_no}_ss{index}_assembly")
            spades_cmd = [
                "spades.py", "--only-assembler", "-t", THREADS,
                "-1", trim_f1, "-2", trim_f2, "-o", sample_assembly_out,
            ]
            run_command(spades_cmd)

    print("\nAll subsampling, trimming, and assembly operations complete!")


# --- PIPELINE STEP 4: RUN FASTANI (ALL-VS-ALL SUBSAMPLES) ---
def run_fast_ani(output_folder): 
    print("=== Executing FastANI (All-vs-All Subsamples) ===")
    
    contig_files = glob.glob(os.path.join(output_folder, "**", "contigs.fasta"), recursive=True)
    contig_files = [f for f in contig_files if os.path.getsize(f) > 0]
    
    if not contig_files:
        print("No contig files found for FastANI.")
        return

    master_list_path = "all_subsamples_contigs_list.txt"
    with open(master_list_path, "w") as f:
        for contig in contig_files:
            f.write(f"{contig}\n")

    os.makedirs("fastani_results", exist_ok=True)
    os.makedirs(os.path.join("fastani_results", "times"), exist_ok=True)
    
    output_file = os.path.join("fastani_results", "fastani_all_vs_all_output.txt")
    time_file = os.path.join("fastani_results", "times", "fastani_all_vs_all_time.txt")
    
    fastani_cmd = [
        "fastANI",
        "--ql", master_list_path,
        "--rl", master_list_path,
        "-o", output_file,
        "-t", THREADS
    ]
    
    print(f"Running FastANI all-vs-all across {len(contig_files)} total subsamples...")
    try:
        start_t = time.time()
        run_command(fastani_cmd)
        elapsed_t = time.time() - start_t
        
        with open(time_file, "w") as tf:
            tf.write(str(elapsed_t))
        print(f"  -> All-vs-All FastANI finished in {elapsed_t:.2f} seconds")
    except Exception as e:
        print(f"Error running all-vs-all FastANI: {e}")
        

# --- PIPELINE STEP 5: RUN SKANI (ALL-VS-ALL SUBSAMPLES) ---
def run_skani(output_folder):
    print("=== Executing skani (All-vs-All Subsamples) ===")
    os.makedirs("skani_results", exist_ok=True)
    os.makedirs(os.path.join("skani_results", "times"), exist_ok=True)
    
    contig_files = glob.glob(os.path.join(output_folder, "**", "contigs.fasta"), recursive=True)
    contig_files = [f for f in contig_files if os.path.getsize(f) > 0]
    
    if not contig_files:
        print("No contig files found for skani.")
        return

    master_list_path = "all_subsamples_contigs_list_skani.txt"
    with open(master_list_path, "w") as f:
        for contig in contig_files:
            f.write(f"{contig}\n")

    skani_out_file = os.path.join("skani_results", "skani_all_vs_all_output.tsv")
    time_file = os.path.join("skani_results", "times", "skani_all_vs_all_time.txt")
    
    skani_cmd = [
        "skani", "triangle",
        "-l", master_list_path,
        "-E",
        "-t", THREADS,
        "-o", skani_out_file
    ]
    
    print(f"Running skani all-vs-all across {len(contig_files)} total subsamples...")
    try:
        start_t = time.time()
        run_command(skani_cmd)
        elapsed_t = time.time() - start_t
        
        with open(time_file, "w") as tf:
            tf.write(str(elapsed_t))
        print(f"  -> All-vs-All skani finished in {elapsed_t:.2f} seconds")
    except Exception as e:
        print(f"Error running all-vs-all skani: {e}")

# --- PIPELINE STEP 6: RUN MASH (ALL-VS-ALL SUBSAMPLES) ---
def run_mash(output_folder):
    print("=== Executing Mash (All-vs-All Subsamples) ===")
    os.makedirs("mash_results", exist_ok=True)
    os.makedirs(os.path.join("mash_results", "times"), exist_ok=True)
    
    contig_files = glob.glob(os.path.join(output_folder, "**", "contigs.fasta"), recursive=True)
    contig_files = [f for f in contig_files if os.path.getsize(f) > 0]
    
    if not contig_files:
        print("No contig files found for Mash.")
        return

    master_list_path = "all_subsamples_contigs_list_mash.txt"
    with open(master_list_path, "w") as f:
        for contig in contig_files:
            f.write(f"{contig}\n")

    sketch_prefix = "mash_subsamples_archive"
    sketch_path = f"{sketch_prefix}.msh"
    
    sketch_cmd = ["mash", "sketch", "-l", master_list_path, "-o", sketch_prefix]
    print("Sketching all subsamples for Mash...")
    
    mash_out_file = os.path.join("mash_results", "mash_all_vs_all_output.tab")
    time_file = os.path.join("mash_results", "times", "mash_all_vs_all_time.txt")
    
    try:
        start_t = time.time()
        run_command(sketch_cmd)
        
        mash_dist_cmd = [
            "mash", "dist",
            "-p", THREADS,
            sketch_path,
            sketch_path
        ]
        
        print("Running Mash dist all-vs-all...")
        with open(mash_out_file, "w") as outfile:
            subprocess.run(mash_dist_cmd, stdout=outfile, check=True)
            
        elapsed_t = time.time() - start_t
        with open(time_file, "w") as tf:
            tf.write(str(elapsed_t))
        print(f"  -> All-vs-All Mash finished in {elapsed_t:.2f} seconds")
    except Exception as e:
        print(f"Error running all-vs-all Mash: {e}")
        

# --- PIPELINE STEP 7: COMPILE ALL RESULTS INTO A SINGLE CSV (ROBUST PARSING) ---
def compile_results_to_csv(output_csv="ani_benchmark_summary.csv"):
    print("=== Compiling Results into CSV ===")
    records = []

    def get_time(subfolder, filename_base):
        time_file = os.path.join(subfolder, "times", f"{filename_base}_time.txt")
        if os.path.exists(time_file):
            try:
                with open(time_file, "r") as tf:
                    return float(tf.read().strip())
            except:
                pass
        return 0.0

    # 1. Parse FastANI results (All-vs-All)
    fastani_output = os.path.join("fastani_results", "fastani_all_vs_all_output.txt")
    fastani_time = get_time("fastani_results", "fastani_all_vs_all")

    if os.path.exists(fastani_output) and os.path.getsize(fastani_output) > 0:
        df_fastani = pd.read_csv(
            fastani_output, sep="\t", header=None, 
            names=["query", "reference", "ani", "aligned_query", "aligned_ref"]
        )
        for _, row in df_fastani.iterrows():
            q_path = str(row["query"])
            r_path = str(row["reference"])
            
            records.append({
                "sample": q_path,
                "subsample": r_path,
                "tool": "FastANI",
                "reference": r_path,
                "ani": float(row["ani"]),
                "metric_extra": float(row["aligned_query"]),
                "time_taken_sec": fastani_time
            })
            
    # 2. Parse skani results (All-vs-All)
    skani_output = os.path.join("skani_results", "skani_all_vs_all_output.tsv")
    skani_time = get_time("skani_results", "skani_all_vs_all")

    if os.path.exists(skani_output) and os.path.getsize(skani_output) > 0:
        df_skani = pd.read_csv(skani_output, sep="\t")
        for _, row in df_skani.iterrows():
            q_path = str(row["Query_file"])
            r_path = str(row["Ref_file"])
            records.append({
                "sample": q_path,
                "subsample": r_path,
                "tool": "skani",
                "reference": r_path,
                "ani": float(row["ANI"]),
                "metric_extra": float(row["Align_fraction_query"]),
                "time_taken_sec": skani_time
            })

    # 3. Parse Mash results (All-vs-All)
    mash_output = os.path.join("mash_results", "mash_all_vs_all_output.tab")
    mash_time = get_time("mash_results", "mash_all_vs_all")

    if os.path.exists(mash_output) and os.path.getsize(mash_output) > 0:
        df_mash = pd.read_csv(mash_output, sep="\t", header=None,
                              names=["reference", "query", "mash_distance", "p_value", "matching_hashes"])
        for _, row in df_mash.iterrows():
            q_path = str(row["query"])
            r_path = str(row["reference"])
            mash_dist = float(row["mash_distance"])
            approx_ani = (1.0 - mash_dist) * 100
            records.append({
                "sample": q_path,
                "subsample": r_path,
                "tool": "Mash",
                "reference": r_path,
                "ani": approx_ani,
                "metric_extra": mash_dist,
                "time_taken_sec": mash_time
            })

    if records:
        summary_df = pd.DataFrame(records)
        summary_df.to_csv(output_csv, index=False)
        print(f"[SUCCESS]: Compiled benchmark statistics saved to {output_csv}")
    else:
        print("[WARNING]: No benchmark results found to compile.")
        
# ==============================================================================
# MAIN EXECUTION PIPELINE
# ==============================================================================
if __name__ == "__main__":
    print("=== Pipeline Started ===")
    df = pd.read_csv(infile, sep="\t")

    df_filtered = df[
        (df["CheckM contamination"] <= contamination_threshold) &
        (df["Assembly Sequencing Tech"] == sequencing_tech)
    ]

    df_filtered = df_filtered.sort_values(by="CheckM completeness", ascending=False)
    df_filtered = df_filtered.head(max_samples)
    
    print(f"Taking top {len(df_filtered)} samples based on highest CheckM completeness.")

    accession_file = f"{organism}_download_accessions.txt"
    df_filtered["Assembly Accession"].to_csv(accession_file, index=False, header=False)

    download_via_ncbi_genome_download(accession_file, out_dir=outfile_for_genomes)
    download_fastqs_from_biosamples(filtered_df=df_filtered, out_dir=outfile_for_fastq)

    sample_fastqs = glob.glob(os.path.join(outfile_for_fastq, "*.fastq"))
    dynamic_reads_target = NO_READS_IN_SUBSAMPLE
    if sample_fastqs:
        dynamic_reads_target = calculate_target_reads_for_20x(outfile_for_genomes, sample_fastqs[0])

    subsample_trim_assemble_paired_end(
        data_folder=outfile_for_fastq,
        output_folder=OUTPUT_FOLDER,
        subsamples=SUBSAMPLES,
        no_reads_in_subsample=dynamic_reads_target,
    )
    
    run_fast_ani(output_folder=OUTPUT_FOLDER)
    run_skani(output_folder=OUTPUT_FOLDER)
    run_mash(output_folder=OUTPUT_FOLDER)
    
    compile_results_to_csv(output_csv)
