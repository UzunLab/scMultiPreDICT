#!/usr/bin/env nextflow
/*
 * scMultiPreDICT pipeline: predicts gene expression from RNA and ATAC predictors for every cell population of
 * 10x Multiome samples. Each step calls one function of the scMultiPreDICT R package.
 *
 * Two entry points (--mode):
 *   raw        Cell Ranger ARC output per sample: QC -> peaks -> whole tissue + cell types -> targets -> models
 *   processed  ready population objects (e.g. the Zenodo objects): targets -> models
 * See README.md for the samplesheet columns and profiles.
 */
nextflow.enable.dsl = 2

// ---------------------------------------------------------------------------------------------------------------
// Processes
// ---------------------------------------------------------------------------------------------------------------

// Installs the R package from its source folder into a library folder shared by all steps
process INSTALL {
    label 'small'
    input:
    path pkg
    output:
    path 'scmp_lib'
    script:
    "scmp_install.R --package ${pkg} --out scmp_lib"
}

// Reads a sample and keeps the cells inside the QC thresholds
process QC {
    tag "${sample}"
    label 'medium'
    publishDir "${params.outdir}/qc", mode: 'copy', pattern: '*_metrics.csv'
    input:
    tuple val(sample), val(genome), val(matrix_dir), val(fragments), val(qc)
    path lib
    output:
    tuple val(sample), path("${sample}_qc.rds"), emit: object
    path "${sample}_qc_metrics.csv"
    script:
    "scmp_qc.R --sample ${sample} --genome ${genome} --matrix_dir ${matrix_dir} --fragments ${fragments} --qc ${qc} --lib ${lib} --out ${sample}_qc.rds"
}

// Calls the sample's peaks (all fragments + labelled cell types with enough cells)
process CALL_PEAKS {
    tag "${sample}"
    label 'medium'
    publishDir "${params.outdir}/peaks", mode: 'copy'
    input:
    tuple val(sample), val(genome), val(labels), path(qc_obj)
    path lib
    output:
    tuple val(sample), path("${sample}_peaks.rds")
    script:
    "scmp_peaks.R --object ${qc_obj} --genome ${genome} --labels ${labels} --min_cells ${params.peak_min_cells} --macs2 ${params.macs2} --lib ${lib} --out ${sample}_peaks.rds"
}

// Builds the whole tissue and each listed cell type, with their train/validation/test cells
process POPULATIONS {
    tag "${sample}"
    label 'large'
    publishDir "${params.outdir}/populations/${sample}", mode: 'copy', pattern: 'populations.tsv'
    input:
    tuple val(sample), val(genome), val(labels), val(cell_types), path(qc_obj), path(peaks)
    path lib
    output:
    tuple val(sample), path("${sample}_*.rds"), emit: objects
    path 'populations.tsv'
    script:
    """
    scmp_populations.R --sample ${sample} --object ${qc_obj} --peaks ${peaks} --labels ${labels} \\
        --cell_types "${cell_types}" --config ${params.config} --min_gene_fraction ${params.min_gene_fraction} --lib ${lib}
    """
}

// Checks a ready population object and splits its cells if needed
process PREPARE {
    tag "${meta.id}"
    label 'medium'
    input:
    tuple val(meta), val(object), val(fragments)
    path lib
    output:
    tuple val(meta), path("${meta.id}.rds")
    script:
    "scmp_prepare.R --object ${object} --population ${meta.id} --fragments ${fragments} --config ${params.config} --lib ${lib} --out ${meta.id}.rds"
}

// Simulated population (test profile)
process SIMULATE {
    label 'small'
    input:
    val meta
    path lib
    output:
    tuple val(meta), path('simulated.rds')
    script:
    "scmp_simulate.R --n_genes 200 --n_cells 300 --lib ${lib} --out simulated.rds"
}

// Target genes of one population
process SELECT_TARGETS {
    tag "${meta.id}"
    label 'medium'
    publishDir "${params.outdir}/targets", mode: 'copy'
    input:
    tuple val(meta), path(obj)
    path lib
    output:
    tuple val(meta), path("${meta.id}_targets.txt"), emit: targets
    path "${meta.id}_targets_details.csv"
    script:
    "scmp_targets.R --object ${obj} --config ${params.config} --lib ${lib} --out ${meta.id}_targets.txt"
}

// Targets of a whole tissue: the union of its cell types' targets
process UNION_TARGETS {
    tag "${meta.id}"
    label 'small'
    publishDir "${params.outdir}/targets", mode: 'copy'
    input:
    tuple val(meta), path(lists)
    path lib
    output:
    tuple val(meta), path("${meta.id}_targets.txt")
    script:
    "scmp_targets.R --union \"${lists.join(' ')}\" --lib ${lib} --out ${meta.id}_targets.txt"
}

// Metacells of one population with peaks or with genome-wide bins
process METACELLS {
    tag "${meta.id} ${rep}"
    label 'large'
    input:
    tuple val(meta), path(obj), val(rep)
    path lib
    output:
    tuple val(meta), val(rep), path("${meta.id}_${rep}_metacells.rds")
    script:
    "scmp_metacells.R --object ${obj} --representation ${rep} --genome ${meta.genome} --config ${params.config} --lib ${lib} --out ${meta.id}_${rep}_metacells.rds"
}

// Models of one chunk of target genes
process FIT {
    tag "${meta.id} ${rep} ${chunk.baseName}"
    label 'fit'
    input:
    tuple val(meta), val(rep), path(metacells), path(obj), path(chunk)
    path lib
    output:
    tuple val(meta), val(rep), path("fit_${chunk.baseName}")
    script:
    def sets = rep == 'bins' ? params.bin_feature_sets : params.feature_sets
    """
    scmp_fit.R --object ${obj} --metacells ${metacells} --targets ${chunk} --feature_sets ${sets} \\
        --cores ${task.cpus} --keep_predictions ${params.keep_predictions} --config ${params.config} --lib ${lib} --out fit_${chunk.baseName}
    """
}

// All chunks of one population and representation in one set of tables
process MERGE {
    tag "${meta.id} ${rep}"
    label 'small'
    publishDir "${params.outdir}/results/${meta.id}", mode: 'copy'
    input:
    tuple val(meta), val(rep), path(chunks)
    output:
    tuple val(meta), val(rep), path("${rep}/metrics.csv"), emit: metrics
    path "${rep}/*"
    script:
    "scmp_merge.R --population ${meta.id} --chunks \"${chunks.join(' ')}\" --out ${rep}"
}

// All populations' metrics and median test Spearman
process SUMMARY {
    label 'small'
    publishDir "${params.outdir}/summary", mode: 'copy'
    input:
    path metrics, stageAs: 'metrics_*.csv'
    output:
    path '*'
    script:
    "scmp_summary.R --metrics \"${metrics.join(' ')}\" --out ."
}

// Reproduction runs: metrics vs a reference table (Zenodo per-gene metrics)
process COMPARE {
    tag "${meta.id} ${rep}"
    label 'small'
    publishDir "${params.outdir}/comparison", mode: 'copy'
    input:
    tuple val(meta), val(rep), path(metrics)
    val reference
    output:
    path "${meta.id}_${rep}_*"
    script:
    """
    scmp_compare.R --population ${meta.id} --metrics ${metrics} --reference ${reference} --tolerance ${params.compare_tolerance} \\
        --only_run_genes ${params.max_targets > 0} --out ${meta.id}_${rep}
    """
}

// ---------------------------------------------------------------------------------------------------------------
// Workflow
// ---------------------------------------------------------------------------------------------------------------

// Empty optional samplesheet fields become the word null, which the R steps read as "not given"
def opt(x) { (x == null || x.toString().trim() == '') ? 'null' : x.toString().trim() }

workflow {
    if (!params.test && !params.input) error "Give a samplesheet with --input (or use -profile test)"
    lib = INSTALL(file(params.package_dir, checkIfExists: true))

    if (params.test) {
        // Simulated population; targets chosen by select_targets()
        populations = SIMULATE([id: 'simulated', sample: 'simulated', genome: 'hg38', level: 'tissue', n_cell_types: 0], lib)
        given_targets = Channel.empty()
    } else if (params.mode == 'raw') {
        rows = Channel.fromPath(params.input, checkIfExists: true).splitCsv(header: true)
        samples = rows.map { r -> [r.sample, r.genome, r.matrix_dir, r.fragments, opt(r.qc)] }
        qc = QC(samples, lib).object
        info = rows.map { r -> [r.sample, r.genome, opt(r.labels), opt(r.cell_types)] }
        peaks = CALL_PEAKS(info.map { s, g, l, c -> [s, g, l] }.join(qc), lib)
        built = POPULATIONS(info.join(qc).join(peaks), lib).objects
        // One item per population; the whole tissue is <sample>_All
        n_types = info.map { s, g, l, c -> [s, [genome: g, n: c == 'null' ? 0 : c.split(';').size()]] }
        populations = built.join(n_types).flatMap { s, files, i ->
            (files instanceof List ? files : [files]).collect { f ->
                def id = f.baseName
                [[id: id, sample: s, genome: i.genome, level: id == "${s}_All" ? 'tissue' : 'cell_type', n_cell_types: i.n], f]
            }
        }
        given_targets = Channel.empty()
    } else if (params.mode == 'processed') {
        rows = Channel.fromPath(params.input, checkIfExists: true).splitCsv(header: true)
        populations = PREPARE(rows.map { r -> [[id: r.population, sample: r.population, genome: r.genome, level: 'given', n_cell_types: 0], r.object, opt(r.fragments)] }, lib)
        // Target lists given in the samplesheet are used as they are
        given_targets = rows.filter { r -> opt(r.targets) != 'null' }.map { r -> [r.population, file(r.targets, checkIfExists: true)] }
    } else {
        error "--mode must be raw or processed"
    }

    // Targets: given lists; select_targets() for cell types and stand-alone populations; union for whole tissues
    given_ids = given_targets.map { id, f -> id }.collect().ifEmpty([]).map { [it] }
    to_select = populations.combine(given_ids).filter { m, f, ids -> !(m.id in ids) && (m.level != 'tissue' || m.n_cell_types == 0) }
        .map { m, f, ids -> [m, f] }
    selected = SELECT_TARGETS(to_select, lib).targets
    union_in = selected.filter { m, t -> m.level == 'cell_type' }
        .map { m, t -> [groupKey(m.sample, m.n_cell_types), t] }.groupTuple()
        .map { k, ts -> [k.toString(), ts] }
        .join(populations.filter { m, f -> m.level == 'tissue' && m.n_cell_types > 0 }.map { m, f -> [m.sample, m] })
        .map { s, ts, m -> [m, ts] }
    unioned = UNION_TARGETS(union_in, lib)
    targets = selected.mix(unioned).map { m, t -> [m.id, t] }
        .mix(given_targets)

    // Metacells per population and representation
    reps = Channel.of('peaks').concat(params.bins ? Channel.of('bins') : Channel.empty())
    metacells = METACELLS(populations.combine(reps), lib)

    // Chunks of target genes; one model job per population, representation and chunk
    // (--max_targets > 0 keeps only the first targets of each population, for trial runs)
    targets_used = params.max_targets > 0
        ? targets.map { id, f -> [id, f.readLines().take(params.max_targets as int)] }
              .collectFile { id, genes -> ["${id}_targets.txt", genes.join('\n') + '\n'] }
              .map { f -> [f.baseName.replaceAll(/_targets$/, ''), f] }
        : targets
    chunks = targets_used.splitText(by: params.chunk_size, elem: 1, file: true)
    objects = populations.map { m, f -> [m.id, f] }
    fit_in = metacells.map { m, rep, mc -> [m.id, m, rep, mc] }
        .combine(objects, by: 0)
        .combine(chunks, by: 0)
        .map { id, m, rep, mc, obj, chunk -> [m, rep, mc, obj, chunk] }
    fits = FIT(fit_in, lib)

    // Merge chunks, summarise, and compare with a reference if given
    merged = MERGE(fits.map { m, rep, d -> [[m.id, rep], m, d] }.groupTuple()
        .map { k, ms, ds -> [ms[0], k[1], ds] }).metrics
    SUMMARY(merged.map { m, rep, f -> f }.collect())
    if (params.compare_to) COMPARE(merged, params.compare_to)
}
