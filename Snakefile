from pathlib import Path
import sys

configfile: "config.yaml"

ROOT = Path(workflow.basedir).resolve()
PYTHON = sys.executable
SAMPLES = list(config["samples"])
DIAG_SAMPLE = config["diagnosis"]["sample"]
DATA_ROOT = config["globus"]["data_root"]
WORK_ROOT = config["outputs"]["work_root"]
FINAL_ROOT = config["outputs"]["final_root"]
INDEX_ROOT = config["index"]["root"]
REFERENCE_ROOT = config["reference"]["root"]
STAR_ROOT = config["star"]["root"]
STAR = f"{STAR_ROOT}/bin/Linux_x86_64_static/STAR"
FASTA = f"{REFERENCE_ROOT}/fasta/genome.fa"
GTF = f"{REFERENCE_ROOT}/genes/genes.gtf"
LEGACY_LOOM = config["diagnosis"]["legacy_loom"]


def bam(sample):
    return f"{DATA_ROOT}/cellranger/{sample}/count/sample_alignments.bam"


def bai(sample):
    return f"{bam(sample)}.bai"


def filtered_h5(sample):
    return f"{DATA_ROOT}/cellranger/{sample}/count/sample_filtered_feature_bc_matrix.h5"


def starsolo_root(strand, sample):
    return f"{WORK_ROOT}/{strand}/{sample}"


rule help:
    default_target: True
    run:
        print("Choose one target: download_inputs, diagnose_legacy_loom, regenerate_velocity")


rule download_sample:
    output:
        bam=f"{DATA_ROOT}/cellranger/{{sample}}/count/sample_alignments.bam",
        bai=f"{DATA_ROOT}/cellranger/{{sample}}/count/sample_alignments.bam.bai",
        h5=f"{DATA_ROOT}/cellranger/{{sample}}/count/sample_filtered_feature_bc_matrix.h5",
    wildcard_constraints:
        sample="|".join(SAMPLES)
    params:
        sample=lambda wc: wc.sample
    shell:
        "{PYTHON} scripts/download_globus.py --config config.yaml --sample {params.sample}"


rule download_legacy_loom:
    output:
        LEGACY_LOOM
    shell:
        "{PYTHON} scripts/download_globus.py --config config.yaml --legacy"


rule download_inputs:
    input:
        [bam(sample) for sample in SAMPLES],
        [bai(sample) for sample in SAMPLES],
        [filtered_h5(sample) for sample in SAMPLES],
        LEGACY_LOOM,


rule acquire_reference:
    output:
        fasta=FASTA,
        gtf=GTF,
    shell:
        "{PYTHON} scripts/acquire_resources.py --config config.yaml reference"


rule acquire_star:
    output:
        STAR
    shell:
        "{PYTHON} scripts/acquire_resources.py --config config.yaml star"


rule build_index:
    input:
        fasta=FASTA,
        gtf=GTF,
        star=STAR,
    output:
        directory(INDEX_ROOT)
    threads: 28
    resources:
        mem_mb=50000
    shell:
        "{PYTHON} scripts/starsolo.py index --config config.yaml --threads {threads}"


rule starsolo_forward_diagnosis:
    input:
        bam=bam(DIAG_SAMPLE),
        bai=bai(DIAG_SAMPLE),
        h5=filtered_h5(DIAG_SAMPLE),
        index=INDEX_ROOT,
        star=STAR,
    output:
        directory(starsolo_root("Forward", DIAG_SAMPLE))
    threads: 14
    resources:
        mem_mb=40000
    shell:
        "{PYTHON} scripts/starsolo.py run --config config.yaml --sample {DIAG_SAMPLE} "
        "--strand Forward --threads {threads} --output {output}"


rule starsolo_reverse:
    input:
        bam=lambda wc: bam(wc.sample),
        bai=lambda wc: bai(wc.sample),
        h5=lambda wc: filtered_h5(wc.sample),
        index=INDEX_ROOT,
        star=STAR,
    output:
        directory(f"{WORK_ROOT}/Reverse/{{sample}}")
    wildcard_constraints:
        sample="|".join(SAMPLES)
    threads: 14
    resources:
        mem_mb=40000
    shell:
        "{PYTHON} scripts/starsolo.py run --config config.yaml --sample {wildcards.sample} "
        "--strand Reverse --threads {threads} --output {output}"


rule make_diagnostic_figures:
    input:
        h5=filtered_h5(DIAG_SAMPLE),
        legacy=LEGACY_LOOM,
        forward=starsolo_root("Forward", DIAG_SAMPLE),
        reverse_counts=starsolo_root("Reverse", DIAG_SAMPLE),
    output:
        total="figures/cpg24h_total_counts.png",
        cells="figures/cpg24h_cell_total_scatter.png",
        genes="figures/cpg24h_gene_total_scatter.png",
        metrics="work/diagnosis/diagnostic_metrics.tsv",
    shell:
        "{PYTHON} scripts/diagnose.py --config config.yaml"


rule diagnose_legacy_loom:
    input:
        rules.make_diagnostic_figures.output


rule build_velocity_outputs:
    input:
        samples=[starsolo_root("Reverse", sample) for sample in SAMPLES],
        h5=[filtered_h5(sample) for sample in SAMPLES],
        gtf=GTF,
    output:
        h5ad=f"{FINAL_ROOT}/cellranger_filtered_velocity.h5ad",
        loom=f"{FINAL_ROOT}/cellranger_filtered_velocity.loom",
        qc=f"{FINAL_ROOT}/qc_metrics.tsv",
        gene_qc=f"{FINAL_ROOT}/gene_qc.tsv.gz",
        sample_qc=f"{FINAL_ROOT}/sample_qc.tsv",
        run_info=f"{FINAL_ROOT}/run_info.yaml",
    threads: 4
    resources:
        mem_mb=32000
    shell:
        "{PYTHON} scripts/build_outputs.py --config config.yaml"


rule regenerate_velocity:
    input:
        rules.build_velocity_outputs.output
