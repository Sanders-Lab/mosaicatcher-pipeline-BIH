rule plot_raw_ideograms_cell_raw:
    input:
        counts="{folder}/{sample}/counts/{sample}.txt.raw.gz",
        cell_select="{folder}/{sample}/cell_selection/labels.tsv",
    output:
        ideogram="{folder}/{sample}/plots/counts/{sample}_ideograms.cellRaw.blRaw.raw.pdf",
    log:
        "{folder}/log/plot_raw_ideograms/{sample}.log",
    conda:
        "../envs/suh_py_base.yaml"
    resources: 
        mem_mb=get_mem_mb_heavy,
        time="01:00:00"
    params:
        ideogram_median_line=config["ideogram_median_line"],
        figsize_w=config["ideogram_figsize_w"],
        figsize_h=config["ideogram_figsize_h"],
        cell_filt=0.,
    container: None
    shell:
        """
        python -u workflow/scripts/strand-ideo/strand_ideo.py \
        --counts_dt {input.counts} \
        --cell_select {input.cell_select} \
        --cell_filt {params.cell_filt} \
        --out_file {output.ideogram} \
        --median_reads_line {params.ideogram_median_line} \
        --figsize_w {params.figsize_w} \
        --figsize_h {params.figsize_h} > {log} 2>&1
        """
        
rule plot_raw_ideograms_cell_filt:
    input:
        counts="{folder}/{sample}/counts/{sample}.txt.raw.gz",
        cell_select="{folder}/{sample}/cell_selection/labels.tsv",
    output:
        ideogram="{folder}/{sample}/plots/counts/{sample}_ideograms.cellFilt.blRaw.raw.pdf",
    log:
        "{folder}/log/plot_raw_ideograms/{sample}.log",
    conda:
        "../envs/suh_py_base.yaml"
    resources: 
        mem_mb=get_mem_mb_heavy,
        time="01:00:00"
    params:
        ideogram_median_line=config["ideogram_median_line"],
        figsize_w=config["ideogram_figsize_w"],
        figsize_h=config["ideogram_figsize_h"],
        cell_filt=config["ashleys_threshold"],
    container: None
    shell:
        """
        python -u workflow/scripts/strand-ideo/strand_ideo.py \
        --counts_dt {input.counts} \
        --cell_select {input.cell_select} \
        --cell_filt {params.cell_filt} \
        --out_file {output.ideogram} \
        --median_reads_line {params.ideogram_median_line} \
        --figsize_w {params.figsize_w} \
        --figsize_h {params.figsize_h} > {log} 2>&1
        """

rule plot_scaled_ideograms_cell_raw:
    input:
        counts="{folder}/{sample}/counts/{sample}.txt.raw.gz",
        cell_select="{folder}/{sample}/cell_selection/labels.tsv",
        norm_dt="{folder}/{sample}/normalizations/hg38/HGSVC.200000.corrected.tsv",
    output:
        ideogram="{folder}/{sample}/plots/counts/{sample}_ideograms.cellRaw.blFilt.scaled.pdf",
    log:
        "{folder}/log/plot_scaled_ideograms/{sample}.log",
    conda:
        "../envs/suh_py_base.yaml"
    resources: 
        mem_mb=get_mem_mb_heavy,
        time="01:00:00"
    params:
        ideogram_median_line=config["ideogram_median_line"],
        figsize_w=config["ideogram_figsize_w"],
        figsize_h=config["ideogram_figsize_h"],
        cell_filt=0.,
    container: None
    shell:
        """
        python -u workflow/scripts/strand-ideo/strand_ideo.py \
        --counts_dt {input.counts} \
        --cell_select {input.cell_select} \
        --cell_filt {params.cell_filt} \
        --norm_dt {input.norm_dt} \
        --out_file {output.ideogram} \
        --median_reads_line {params.ideogram_median_line} \
        --figsize_w {params.figsize_w} \
        --figsize_h {params.figsize_h} > {log} 2>&1
        """

rule plot_scaled_ideograms_cell_filt:
    input:
        counts="{folder}/{sample}/counts/{sample}.txt.raw.gz",
        cell_select="{folder}/{sample}/cell_selection/labels.tsv",
        norm_dt="{folder}/{sample}/normalizations/hg38/HGSVC.200000.corrected.tsv",
    output:
        ideogram="{folder}/{sample}/plots/counts/{sample}_ideograms.cellFilt.blFilt.scaled.pdf",
    log:
        "{folder}/log/plot_scaled_ideograms/{sample}.log",
    conda:
        "../envs/suh_py_base.yaml"
    resources: 
        mem_mb=get_mem_mb_heavy,
        time="01:00:00"
    params:
        ideogram_median_line=config["ideogram_median_line"],
        figsize_w=config["ideogram_figsize_w"],
        figsize_h=config["ideogram_figsize_h"],
        cell_filt=config["ashleys_threshold"],
    container: None
    shell:
        """
        python -u workflow/scripts/strand-ideo/strand_ideo.py \
        --counts_dt {input.counts} \
        --cell_select {input.cell_select} \
        --cell_filt {params.cell_filt} \
        --norm_dt {input.norm_dt} \
        --out_file {output.ideogram} \
        --median_reads_line {params.ideogram_median_line} \
        --figsize_w {params.figsize_w} \
        --figsize_h {params.figsize_h} > {log} 2>&1
        """
