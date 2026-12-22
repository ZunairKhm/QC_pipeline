    #!/usr/bin/env nextflow
    nextflow.enable.dsl=2

    include { FASTP } from './modules/nf-core/fastp/main'
    include { SYLPH_PROFILE } from './modules/nf-core/sylph/profile/main' 
    include { SYLPH_QUERY } from './modules/nf-core/sylph/query/main'     
    include { KRAKEN2_KRAKEN2 } from './modules/nf-core/kraken2/kraken2/main'          

    params.kingfisher   = null
    params.filepath       = null
    params.outdir         = 'results'
    params.runkraken2     = false
    params.runsylphquery  = false
    params.runtracsalign  = false
    // alternatives to TRACS for strain tracking, both off the same fastp reads
    params.runstrainphlan = false   // MetaPhlAn profile + StrainPhlAn consensus markers per sample
    params.runphlame      = false   // PHLAME clade frequencies per sample x species in --phlame_dbs


    params.filter_method = 'none' // Options: 'deacon' or 'nohuman' or 'none'

    // Set --run_label when running batches into a shared --outdir, so each batch writes its
    // own manifest instead of overwriting (and wiping) the previous batch's.
    params.run_label = null

    def runSuffix() { params.run_label ? ".${params.run_label}" : '' }

    // Each stage drops a small file of the sample IDs that reached it into this directory;
    // the onComplete handler reads them back to build the completion manifest.
    def manifestDir() { "${params.outdir}/.manifest${runSuffix()}" }

    // reads a "<unit>\t<v1>\t<v2>..." file from the manifest dir into unit -> column value
    def unitColumnFrom(String name, int col) {
        def f = file("${manifestDir()}/${name}")
        def out = [:]
        if (f.exists()) {
            f.readLines().each { line ->
                def parts = line.trim().split('\t')
                if (parts.size() > col) out[parts[0]] = parts[col]
            }
        }
        return out
    }

    def sampleIdsFrom(String name) {
        def f = file("${manifestDir()}/${name}")
        f.exists() ? f.readLines()*.trim().findAll { it } as Set : [] as Set
    }

    // Failed samples are skipped (errorStrategy 'ignore'), so compare the samples that
    // entered the pipeline against those each stage actually produced output for.
    // Must live in a function: `params`/`log` don't resolve inside the onComplete closure.
    def writeSampleManifest() {
        def all = sampleIdsFrom('all_samples.txt')
        if (!all) {
            log.warn "No samples were recorded - skipping completion manifest."
            return
        }

        def stages = [
            ['fastp', sampleIdsFrom('fastp_samples.txt')],
            ['sylph_profile', sampleIdsFrom('sylph_profile_samples.txt')]
        ]
        if (params.runsylphquery) stages << ['sylph_query', sampleIdsFrom('sylph_query_samples.txt')]
        if (params.runkraken2)    stages << ['kraken2', sampleIdsFrom('kraken2_samples.txt')]
        if (params.runtracsalign) stages << ['tracs_align', sampleIdsFrom('tracs_align_samples.txt')]
        if (params.runstrainphlan) stages << ['strainphlan_markers', sampleIdsFrom('strainphlan_samples.txt')]
        if (params.runphlame)      stages << ['phlame', sampleIdsFrom('phlame_samples.txt')]

        // units are merged from one or more runs, so report that alongside the stage outcomes
        def unitRuns   = unitColumnFrom('unit_runs.txt', 1)
        def mergeState = unitColumnFrom('merge_status.txt', 3)

        def report = file("${params.outdir}/sample_manifest${runSuffix()}.tsv")
        report.parent.mkdirs()
        report.text = (
            [(['sample_id', 'runs', 'merge'] + stages.collect { stage -> stage[0] }).join('\t')] +
            all.sort().collect { id ->
                ([id, unitRuns.get(id, '1'), mergeState.get(id, 'single_run')] +
                 stages.collect { stage -> stage[1].contains(id) ? 'PASS' : 'FAIL' }).join('\t')
            }
        ).join('\n') + '\n'

        def partial = mergeState.findAll { _k, v -> v == 'PARTIAL' }.keySet()
        if (partial) {
            log.warn "${partial.size()} unit(s) merged from fewer runs than expected: ${partial.sort().join(', ')}"
        }

        log.info "Sample manifest: ${report}"
        stages.each { stage ->
            def missing = all - stage[1]
            if (missing) {
                log.warn "${missing.size()}/${all.size()} sample(s) produced no ${stage[0]} output: ${missing.sort().join(', ')}"
            }
        }
    }

    workflow {

        // Cluster settings (account, databases, container engine) only come from a profile.
        if (!(workflow.profile.tokenize(',').any { it in ['setonix', 'spartan'] }))
            error "Choose a cluster profile: -profile setonix or -profile spartan (see conf/)"

        // A missing database only surfaces when its task fails, and errorStrategy 'ignore'
        // would then skip every sample after its reads were already downloaded - check first.
        def required_dbs = [sylph_95_db: params.sylph_95_db]
        if (params.runsylphquery) required_dbs.sylph_99_db    = params.sylph_99_db
        if (params.runkraken2)    required_dbs.kraken2_db     = params.kraken2_db
        if (params.runtracsalign) required_dbs.tracs_refseqs  = params.tracs_refseqs
        if (params.runtracsalign) required_dbs.tracs_database = params.tracs_database
        if (params.filter_method == 'nohuman') required_dbs.nohuman_db   = params.nohuman_db
        if (params.filter_method == 'deacon')  required_dbs.deacon_index = params.deacon_index
        if (params.runstrainphlan) required_dbs.metaphlan_db = params.metaphlan_db
        if (params.runphlame)      required_dbs.phlame_dbs   = params.phlame_dbs
        required_dbs.each { name, path ->
            if (!path || !file(path).exists()) error "--${name} not found: ${path}"
        }

        // Clear last run's stage files: collectFile writes nothing for a stage that produced
        // no output, so stale files would otherwise be read back as false PASSes.
        file(manifestDir()).deleteDir()

        reads_ch = Channel.empty()

        if (params.kingfisher && !params.filepath) {

            def acc_file = file(params.kingfisher)

            // kingfisher annotate needs a file, so materialise a comma-separated list into one
            accession_file_ch = acc_file.exists()
                ? channel.fromPath(acc_file)
                : channel.of(params.kingfisher.split(',') as List).flatten()
                         .collectFile(name: 'accessions.txt', newLine: true)

            KINGFISHER_ANNOTATE(accession_file_ch)

            // One unit per sample. Runs of a sample are grouped by sample_accession; where a
            // sample mixes paired and single runs the single ones are dropped, since the two
            // layouts cannot be concatenated into one pair of files.
            sample_rows_ch = KINGFISHER_ANNOTATE.out.tsv
                .splitCsv(header: true, sep: '\t')
                .map { row -> tuple(row.sample_accession, row) }
                .groupTuple()

            units_ch = sample_rows_ch.flatMap { sample, rows ->
                def paired = rows.findAll { (it.library_layout ?: '').toUpperCase() != 'SINGLE' }
                def keep   = paired ?: rows
                def single_end = paired.isEmpty()
                // name the unit after its first run accession; sorted so the id is stable
                // across runs, otherwise -resume would miss every merged unit
                def id = keep.collect { it.run }.sort().first()
                keep.collect { r ->
                    tuple(groupKey([id: id, single_end: single_end, n_runs: keep.size()], keep.size()), r.run)
                }
            }

            units_ch
                .map { key, run -> "${key.id}\t${run}\t${key.single_end}\t${key.n_runs}" }
                .collectFile(name: "units${runSuffix()}.tsv", newLine: true, storeDir: "${params.outdir}/metadata",
                             seed: "unit_id\trun\tsingle_end\tn_runs")

            // record what the mixed-layout rule discarded, so the loss is visible
            sample_rows_ch
                .flatMap { sample, rows ->
                    def paired = rows.findAll { (it.library_layout ?: '').toUpperCase() != 'SINGLE' }
                    paired ? rows.findAll { (it.library_layout ?: '').toUpperCase() == 'SINGLE' }
                                 .collect { "${sample}\t${it.run}\tsingle_end_run_in_mixed_sample" } : []
                }
                .collectFile(name: "dropped_runs${runSuffix()}.tsv", newLine: true, storeDir: "${params.outdir}/metadata",
                             seed: "sample_accession\trun\treason")

            units_ch
                .map { key, _run -> "${key.id}\t${key.n_runs}" }
                .unique()
                .collectFile(name: 'unit_runs.txt', newLine: true, storeDir: manifestDir())

            KINGFISHER_GET(units_ch)

            // groupKey releases each unit as soon as its n_runs downloads land, rather than
            // waiting for the whole accession list. remainder keeps partly-failed units.
            grouped_ch = KINGFISHER_GET.out.reads
                .groupTuple(by: 0, remainder: true)
                .map { key, per_run -> tuple([id: key.id, single_end: key.single_end, n_runs: key.n_runs], per_run) }

            // Only a unit that was *meant* to have one run skips merging. A multi-run unit
            // reduced to one surviving download must still go through MERGE_RUNS, otherwise it
            // would pass through looking complete with no PARTIAL record.
            branched_ch = grouped_ch.branch { meta, per_run ->
                one_run: per_run.size() == 1 && meta.n_runs == 1
                many_runs: true
            }

            single_run_ch = branched_ch.one_run
                .map { meta, per_run ->
                    def fq = per_run.flatten().sort { a, b -> a.name <=> b.name }
                    // ENA sometimes ships a third, unpaired file (<run>.fastq.gz) next to
                    // <run>_1/_2; nohuman only takes one or two inputs, so without this the
                    // orphan alone went through as a single-end sample. MERGE_RUNS already
                    // drops such orphans for multi-run units.
                    def mates = fq.findAll { it.name ==~ /.*_[12]\.fastq\.gz/ }
                    if (mates.size() == 2) fq = mates
                    tuple([id: meta.id, single_end: fq.size() == 1], fq)
                }

            MERGE_RUNS(branched_ch.many_runs.map { meta, per_run ->
                tuple(meta, per_run.flatten().sort { a, b -> a.name <=> b.name })
            })

            MERGE_RUNS.out.log
                .splitCsv(header: true, sep: '\t')
                .map { row -> "${row.unit_id}\t${row.expected_runs}\t${row.merged_runs}\t${row.status}" }
                .collectFile(name: 'merge_status.txt', newLine: true, storeDir: manifestDir())

            // a one-file glob yields a bare Path, not a list; downstream does fq_files.size()
            merged_ch = MERGE_RUNS.out.merged.map { meta, fq ->
                tuple([id: meta.id, single_end: meta.single_end], fq instanceof List ? fq : [fq])
            }

            reads_ch = single_run_ch.mix(merged_ch)

    } else if (params.filepath && !params.kingfisher) {
        

            def fastq_dir = file(params.filepath)

            reads_ch = Channel
                .fromPath(fastq_dir + '/*.fastq.gz')
                .ifEmpty { error "No FASTQ files found in directory: ${fastq_dir}" }
                .map { f ->
                    def matcher = f.name =~ /(.+?)(?:[_-]R?([12])(?:_001)?)?\.fastq\.gz/
                    if (!matcher) error "File '${f.name}' does not match FASTQ pattern"
                    def id = matcher[0][1]
                    def is_single_end = matcher[0][2] == null
                    tuple([id: id, single_end: is_single_end], f)
                }
                .groupTuple(by: 0)
                .map { meta, files -> tuple(meta, files.sort()) }

           

        }
    else {
        error "No valid input source specified. Use either --kingfisher and a file of line separated accessions or list accessions directly, or --filepath and a file path to a directory containing fastq files."
    }

    reads_ch.view { meta, files -> "Raw file recieved: ${meta.id} -> ${files*.name}" }
    reads_ch.map { meta, _files -> meta.id }
        .collectFile(name: 'all_samples.txt', newLine: true, storeDir: manifestDir())

// ---------------------------------------------------------
    // Filtering Logic (Deacon vs Nohuman)
    // ---------------------------------------------------------
    def filtered_reads_ch = Channel.empty()

    if (params.filter_method == 'none') {
        filtered_reads_ch = reads_ch
    } else if (params.filter_method == 'deacon') {
        if (!params.deacon_index) {
            error "Please provide --deacon_index when using filter_method 'deacon'"
        }
        deacon_index_ch = Channel.value(file(params.deacon_index))
        
        DEACON_FILTER(reads_ch, deacon_index_ch)
        filtered_reads_ch = DEACON_FILTER.out.filtered_reads

    } else if (params.filter_method == 'nohuman') {
        if (!params.nohuman_db) {
            error "Please provide --nohuman_db when using filter_method 'nohuman'"
        }
        nohuman_db_ch = Channel.value(file(params.nohuman_db))
        
        NOHUMAN_FILTER(reads_ch, nohuman_db_ch)
        filtered_reads_ch = NOHUMAN_FILTER.out.filtered_reads

    } else  {
        error "Invalid --filter_method specified. Must be 'deacon', 'nohuman', or 'none'."
    }

    // Run FASTP
        FASTP(
            filtered_reads_ch,
            [],  // adapter_fasta
            [],  // discard_trimmed_pass
            [],  // save_trimmed_fail
            [] // save_merged
        )

    //fastp_ch.reads.view { meta, files -> "FASTP output: ${meta.id} -> ${files*.name}" }
    FASTP.out.reads.map { meta, _reads -> meta.id }
        .collectFile(name: 'fastp_samples.txt', newLine: true, storeDir: manifestDir())

// Path to Sylph database
sylph_95_db_ch = channel.value(file(params.sylph_95_db))
sylph_99_db_ch = channel.value(file(params.sylph_99_db))

// Run Sylph
sylph_profile_ch = SYLPH_PROFILE(FASTP.out.reads, sylph_95_db_ch)
if (params.runsylphquery) {    
sylph_query_ch = SYLPH_QUERY(FASTP.out.reads, sylph_99_db_ch)
}

    // View outputs
    sylph_profile_ch.profile_out.view { meta, tsv_files ->
    "Sylph profile: ${meta.id} -> ${tsv_files*.name}"
    }
    sylph_profile_ch.profile_out.map { meta, _tsv_files -> meta.id }
        .collectFile(name: 'sylph_profile_samples.txt', newLine: true, storeDir: manifestDir())

    if (params.runsylphquery) {
        sylph_query_ch.query_out.view { meta, tsv_files ->
        "Sylph query: ${meta.id} -> ${tsv_files*.name}"
        }
        sylph_query_ch.query_out.map { meta, _tsv_files -> meta.id }
            .collectFile(name: 'sylph_query_samples.txt', newLine: true, storeDir: manifestDir())
    }


if (params.runkraken2) {
    KRAKEN2_KRAKEN2 (
            FASTP.out.reads,
            file(params.kraken2_db),
            false,                                           // Don't save classified FASTQ files
            false                                            // Don't save the massive raw assignment file
        )

    KRAKEN2_KRAKEN2.out.report.map { meta, _report -> meta.id }
        .collectFile(name: 'kraken2_samples.txt', newLine: true, storeDir: manifestDir())
}

if (params.runtracsalign) {
    if (!params.tracs_refseqs) {
        error "Please provide --tracs_refseqs (path to reference fasta file(s)) when using --runtracsalign"
    }
    if (!params.tracs_database) {
        error "Please provide --tracs_database (a sourmash .sbt.zip) when using --runtracsalign"
    }
    tracs_refseqs_ch  = Channel.value(file(params.tracs_refseqs))
    tracs_database_ch = Channel.value(file(params.tracs_database))

    // Reference selection is pulled out ahead of the alignment: it records how much work
    // each sample is (references x input GB) and its gather result is handed to the
    // alignment so the reads are not sketched and gathered a second time.
    TRACS_GATHER(FASTP.out.reads, tracs_database_ch)

    tracs_sized_ch = TRACS_GATHER.out.sized.map { meta, fq, csv, refcount, input_gb ->
        def rc = refcount as Integer
        tuple(meta, fq, csv, rc, rc * (input_gb as Double))
    }

    // the inputs to the runtime model, kept because work dirs get cleaned up long before
    // there is enough data to re-fit it
    TRACS_GATHER.out.sized
        .map { meta, _fq, _csv, refcount, input_gb -> "${meta.id}\t${refcount}\t${input_gb}" }
        .collectFile(name: "tracs_sizing${runSuffix()}.tsv", newLine: true,
                     storeDir: "${params.outdir}/metadata",
                     seed: "sample\trefcount\tinput_gb")

    TRACS_ALIGN(tracs_sized_ch, tracs_refseqs_ch, tracs_database_ch)

    TRACS_ALIGN.out.align_out.view { meta, out -> "TRACS align: ${meta.id} -> ${out.name}" }
    TRACS_ALIGN.out.align_out.map { meta, _dir -> meta.id }
        .collectFile(name: 'tracs_align_samples.txt', newLine: true, storeDir: manifestDir())
}

// ---------------------------------------------------------
// StrainPhlAn (per-sample half). MetaPhlAn maps the reads to the marker database and keeps
// the SAM; sample2markers turns that into per-SGB consensus markers. Everything after that
// (strainphlan trees, pairwise distances) is cohort-level and runs outside the pipeline on
// results/strainphlan/consensus_markers, the same way tracs distance does for TRACS.
// ---------------------------------------------------------
if (params.runstrainphlan) {
    if (!params.metaphlan_db || !params.metaphlan_index) {
        error "Please provide --metaphlan_db (database directory) and --metaphlan_index (e.g. mpa_vJan26_CHOCOPhlAnSGB_202605) when using --runstrainphlan"
    }
    metaphlan_db_ch = Channel.value(file(params.metaphlan_db, checkIfExists: true))

    METAPHLAN(FASTP.out.reads, metaphlan_db_ch)
    SAMPLE2MARKERS(METAPHLAN.out.sam, metaphlan_db_ch)

    SAMPLE2MARKERS.out.markers.map { meta, _json -> meta.id }
        .collectFile(name: 'strainphlan_samples.txt', newLine: true, storeDir: manifestDir())
}

// ---------------------------------------------------------
// PHLAME. One species per line of --phlame_dbs (tsv with header: name, reference,
// classifier). The reads are aligned to that species' reference genome - which has to be
// the genome the classifier was built against, its SNP positions are coordinates on it -
// and `phlame classify` reports the frequency of each clade of the classifier's phylogeny.
// ---------------------------------------------------------
if (params.runphlame) {
    if (!params.phlame_dbs) {
        error "Please provide --phlame_dbs (tsv: name<TAB>reference<TAB>classifier) when using --runphlame"
    }
    def phlame_rows = file(params.phlame_dbs, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
    phlame_dbs_ch = Channel.fromList(phlame_rows)
        .map { row -> tuple(row.name, file(row.reference, checkIfExists: true), file(row.classifier, checkIfExists: true)) }

    PHLAME_INDEX(phlame_dbs_ch)

    PHLAME_ALIGN(FASTP.out.reads.combine(PHLAME_INDEX.out.indexed))
    PHLAME_CLASSIFY(PHLAME_ALIGN.out.bam)

    // a sample counts as done once every species in --phlame_dbs has an output
    def n_phlame_dbs = phlame_rows.size()
    PHLAME_CLASSIFY.out.frequencies
        .map { meta, _species, _csv -> tuple(meta.id, 1) }
        .groupTuple()
        .filter { _id, ones -> ones.size() == n_phlame_dbs }
        .map { id, _ones -> id }
        .collectFile(name: 'phlame_samples.txt', newLine: true, storeDir: manifestDir())
}


    workflow.onComplete {
        writeSampleManifest()
    }

    } // end workflow




    // ----------- Processes --------------

    process KINGFISHER_GET {
        tag "$accession"
        //publishDir "${params.outdir}/raw_data", mode: 'copy'

        // Retry transient download failures, then skip an accession that keeps failing
        // (withdrawn/restricted). A plain 'retry' aborts the entire run once retries run out.
        errorStrategy { task.attempt <= 3 ? 'retry' : 'ignore' }
        maxRetries 3

        input:
        tuple val(meta), val(accession)

        output:
        tuple val(meta), path("*.fastq.gz"), emit: reads

        script:
        """
        kingfisher get -r ${accession} -m ena-ascp ena-ftp aws-http --output-directory . -t $task.cpus -f "fastq.gz"
        """
    }

process DEACON_FILTER {
    tag "$meta.id"
    publishDir "${params.outdir}/deacon_log",  mode: 'copy', pattern: "*.deacon.log"
    //publishDir "${params.outdir}/processed_reads", mode: 'copy', pattern: "*filt*.fq.gz" 

    input:
    tuple val(meta), path(fq_files)
    path(deacon_index_file)

    output:
    tuple val(meta), path("${meta.id}.filt*.fq.gz"), emit: filtered_reads  // More specific pattern
    tuple val(meta), path("${meta.id}.deacon.log"), emit: deacon_log

    script:
    def cmd
    def outputs

    if (fq_files.size() == 2) {
        // paired-end
        cmd = "deacon filter -d ${deacon_index_file} ${fq_files[0]} ${fq_files[1]} -o ${meta.id}.filt.R1.fq.gz -O ${meta.id}.filt.R2.fq.gz -s ${meta.id}.deacon.log"
        outputs = "${meta.id}.filt.R1.fq.gz ${meta.id}.filt.R2.fq.gz"
    } else {
        // single-end
        cmd = "deacon filter -d ${deacon_index_file} ${fq_files[0]} -o ${meta.id}.filt.fq.gz -s ${meta.id}.deacon.log"
        outputs = "${meta.id}.filt.fq.gz"
    }

    """
    echo "Processing sample: ${meta.id}"
    echo "Input files: ${fq_files*.name.join(' ')}"
    echo "Index file: ${deacon_index_file}"

    $cmd
    ls -lh $outputs
    """
}

process NOHUMAN_FILTER {
    tag "$meta.id"
    publishDir "${params.outdir}/nohuman_log", mode: 'copy', pattern: "*.report"

    input:
    tuple val(meta), path(fq_files)
    path(nohuman_db)

    output:
    // nohuman natively appends 'nohuman' to the filename before .fastq.gz
    tuple val(meta), path("*nohuman*.fq.gz"), emit: filtered_reads
    tuple val(meta), path("*.report"), emit: nohuman_report

    script:
    def cmd
    if (fq_files.size() == 2) {
        cmd = "nohuman -D ${nohuman_db} -k ${meta.id}.kraken.out -r ${meta.id}.kraken.report ${fq_files[0]} ${fq_files[1]}"
    } else {
        cmd = "nohuman -D ${nohuman_db} -k ${meta.id}.kraken.out -r ${meta.id}.kraken.report ${fq_files[0]}"
    }

    """
    echo "Processing sample: ${meta.id} with nohuman"
    echo "Database: ${nohuman_db}"

    $cmd
    """
}

// tracs align picks its references with sourmash and only then starts aligning. Running
// just the reference-selection half up front records how much work each sample is
// (references x input GB; before the read screen, runtime tracked that product at r=0.987
// across 759 aligns) and, since the patched tracs accepts a precomputed gather csv
// (TRACS_GATHER_CSV), the result is handed to TRACS_ALIGN rather than computed twice.
process TRACS_GATHER {
    tag "$meta.id"

    input:
    tuple val(meta), path(fq_files)
    path(tracs_database)

    output:
    // the gather csv goes to TRACS_ALIGN so it is not recomputed there
    tuple val(meta), path(fq_files), path("${meta.id}_sourmash_hits.csv"), env('REFCOUNT'), env('INPUT_GB'), emit: sized

    script:
    def fq_list     = fq_files instanceof List ? fq_files : [fq_files]
    def input_reads = fq_list.join(' ')
    def py_files    = fq_list.collect { "\"${it}\"" }.join(', ')
    """
    export MPLCONFIGDIR="\$PWD/.mplconfig"
    export XDG_CACHE_HOME="\$PWD/.cache"
    export TRACS_GATHER_CORES=\$(nproc)
    # fastgather (branchwater), as batches 00-06 used, rather than upstream's classic gather:
    # it can break ties differently and shift the reference set by one or two on diverse
    # samples, but keeps new batches consistent with the old ones and avoids classic gather's
    # 8-20 min (up to hours) single-threaded run. The image's tracs gathers classically
    # unless TRACS_FASTGATHER=1, and silently falls back to classic gather when the plugin
    # is missing, so its absence is made an error here instead.
    export TRACS_FASTGATHER=1
    python3 -c 'import sourmash_plugin_branchwater' || { echo "sourmash_plugin_branchwater missing - fastgather unavailable" >&2; exit 1; }

    # Calls tracs' own run_gather rather than reimplementing sketch+fastgather here. The
    # reference list is not the gather csv, it is that csv after the p_match / coverage-ratio
    # filter in utils.py - reimplementing the two commands alone counted 88 references on a
    # sample tracs aligned 28 of. Going through the library keeps this count identical to the
    # one align arrives at by construction, and keeps it that way if the filter changes.
    python3 - <<'PY'
import os, tempfile
from zipfile import ZipFile
from tracs.utils import run_gather, is_valid_sourmash_db

outdir = os.path.join(os.getcwd(), "")
temp_dir = os.path.join(tempfile.mkdtemp(dir=outdir), "")

# same database resolution align does before it gathers
db = "${tracs_database}"
if is_valid_sourmash_db(db):
    smdb = db
else:
    with ZipFile(db, "r") as archive:
        archive.extract("sourmashDB.sbt.zip", temp_dir)
        smdb = temp_dir + "sourmashDB.sbt.zip"

refs = run_gather(
    input_files=[${py_files}],
    databasefile=smdb,
    output=outdir + "${meta.id}_sourmash_hits",
    temp_dir=temp_dir,
)
open("refcount.txt", "w").write(str(len(refs)))
PY

    export REFCOUNT=\$(cat refcount.txt)
    # -L because the reads are symlinked in, so the link's own size is not the file's
    export INPUT_GB=\$(stat -Lc%s ${input_reads} | awk '{s+=\$1} END {printf "%.4f", s/1e9}')

    echo "sizing: \$REFCOUNT references, \$INPUT_GB GB input"
    """
}

process TRACS_ALIGN {
    tag "$meta.id"
    // one tar per sample instead of ~3 files per reference, for the project file quota
    publishDir "${params.outdir}/tracs_align", mode: 'copy',
        pattern: params.tracs_tar ? "${meta.id}.tracs.tar" : "${meta.id}"

    input:
    tuple val(meta), path(fq_files), path(gather_csv), val(refcount), val(work_units)
    path(tracs_refseqs)
    path(tracs_database)

    output:
    // The task runs in node-local /tmp (scratch = '/tmp'), and every declared output is copied
    // back to the scratch work dir. Declaring both the dir and its tar put each sample's tracs
    // output on scratch twice (~460-580GB extra per metalog batch), so only one is declared.
    tuple val(meta), path(params.tracs_tar ? "${meta.id}.tracs.tar" : "${meta.id}"), emit: align_out

    script:
    def input_reads = fq_files instanceof List ? fq_files.join(' ') : fq_files
    // $HOME is read-only in the container, so point matplotlib/fontconfig at the work dir
    """
    export MPLCONFIGDIR="\$PWD/.mplconfig"
    export XDG_CACHE_HOME="\$PWD/.cache"

    # nproc reads the cgroup CPU affinity, i.e. the real grant. On Spartan that equals
    # task.cpus; on Pawsey it did not (cpus were granted in proportion to memory, and the
    # container wrapper strips SLURM_CPUS_PER_TASK), so it is kept as the portable source.
    CORES=\$(nproc)

    # TRACS_GATHER already ran the gather (fastgather) on these reads, so its csv is handed
    # over and the sketch + gather are skipped here. TRACS_GATHER_CORES would only matter if
    # the csv were missing and align had to gather itself.
    export TRACS_GATHER_CORES=\$CORES
    export TRACS_GATHER_CSV="\$PWD/${gather_csv}"

    # One minimap2 pass against all ${refcount} matched references at once finds which
    # reads can align to which reference; each per-reference alignment then only sees
    # those reads instead of the whole read set (the alignment stage used to cost
    # references x reads). A read reported against more than MAX_HITS references is
    # aligned to all of them, so no reference ever misses a read it would have aligned.
    # The cap trades screen output volume against promiscuous reads: measured on the same
    # inputs, 200 beat 50 on a 39-reference sample (22 vs 25 min; 163 vs 143k promiscuous
    # pairs) while 50 beat 200 on a 261-reference sample (29 vs 40 min), so it scales as
    # ~8000/references, clamped to [50, 200]. Outputs are identical at any cap.
    export TRACS_SCREEN=1
    export TRACS_SCREEN_MAX_HITS=\$(( 8000 / ${refcount} > 200 ? 200 : (8000 / ${refcount} < 50 ? 50 : 8000 / ${refcount}) ))

    # Per-reference alignments are small once screened, so run many at once with few
    # threads each (samtools sort is capped at 256M/thread inside tracs, so 12 workers stay
    # well under 20 GB). The posterior stage (pure python, one reference at a time
    # upstream) runs in a process pool and is now the longest phase on reference-rich
    # samples (9 of 16.5 min on a 179-reference sample at 6 workers); each worker holds
    # ~1-2 GB for a large genome, hence the cap of 8 inside a 20 GB request.
    export TRACS_ALIGN_WORKERS=\$(( CORES / 2 > 2 ? CORES / 2 : 2 ))
    export TRACS_POSTERIOR_WORKERS=\$(( CORES < 8 ? CORES : 8 ))

    tracs align \\
        -i ${input_reads} \\
        --database ${tracs_database} \\
        --refseqs ${tracs_refseqs} \\
        -o ${meta.id} \\
        -p ${meta.id} \\
        -t \$CORES

    ${params.tracs_tar ? "tar -cf ${meta.id}.tracs.tar ${meta.id}" : ''}
    """
}

process KINGFISHER_ANNOTATE {
    tag "${accessions.name}"
    publishDir "${params.outdir}/metadata", mode: 'copy'

    // every unit is derived from this, so a silent skip here would empty the whole run
    errorStrategy 'terminate'

    input:
    path(accessions)

    output:
    path("run_metadata.tsv"), emit: tsv

    script:
    """
    kingfisher annotate --run-identifiers-list ${accessions} --all-columns -f tsv > run_metadata.tsv
    """
}

process MERGE_RUNS {
    tag "$meta.id"
    publishDir "${params.outdir}/merge_logs", mode: 'copy', pattern: "*.merge.tsv"

    input:
    tuple val(meta), path(fq_files)

    output:
    tuple val(meta), path("${meta.id}*.fq.gz"), emit: merged
    path "${meta.id}.merge.tsv"               , emit: log

    script:
    """
    # gzip members concatenate directly, so this needs no decompression
    shopt -s nullglob
    r1=( *_1.fastq.gz ); r2=( *_2.fastq.gz ); se=()
    for f in *.fastq.gz; do
        case "\$f" in *_1.fastq.gz|*_2.fastq.gz) ;; *) se+=( "\$f" );; esac
    done

    if [ "${meta.single_end}" = "true" ]; then
        if [ \${#r1[@]} -gt 0 ]; then
            echo "ERROR: ${meta.id} is single-end but paired files were downloaded" >&2; exit 1
        fi
        cat "\${se[@]}" > ${meta.id}.fq.gz
        merged=\${#se[@]}
    else
        if [ \${#r1[@]} -ne \${#r2[@]} ]; then
            echo "ERROR: ${meta.id} has \${#r1[@]} R1 but \${#r2[@]} R2 files" >&2; exit 1
        fi
        if [ \${#se[@]} -gt 0 ]; then
            echo "ERROR: ${meta.id} is paired-end but \${#se[@]} unpaired file(s) arrived" >&2; exit 1
        fi
        cat "\${r1[@]}" > ${meta.id}_1.fq.gz
        cat "\${r2[@]}" > ${meta.id}_2.fq.gz
        merged=\${#r1[@]}
    fi

    # a download skipped by errorStrategy 'ignore' would otherwise merge silently short
    status=COMPLETE
    [ "\$merged" -eq "${meta.n_runs}" ] || status=PARTIAL
    printf 'unit_id\\texpected_runs\\tmerged_runs\\tlayout\\tstatus\\n' > ${meta.id}.merge.tsv
    printf '%s\\t%s\\t%s\\t%s\\t%s\\n' "${meta.id}" "${meta.n_runs}" "\$merged" \\
        "\$([ "${meta.single_end}" = "true" ] && echo single || echo paired)" "\$status" >> ${meta.id}.merge.tsv
    """
}

// MetaPhlAn against the full marker database. The profile is a by-product here: the point
// is the SAM of marker alignments, which sample2markers needs and which cannot be
// regenerated from the profile or the mapout.
process METAPHLAN {
    tag "$meta.id"
    publishDir "${params.outdir}/metaphlan_profile", mode: 'copy', pattern: "*.metaphlan.tsv"

    input:
    tuple val(meta), path(fq_files)
    path(metaphlan_db)

    output:
    tuple val(meta), path("${meta.id}.sam.bz2")      , emit: sam
    tuple val(meta), path("${meta.id}.metaphlan.tsv"), emit: profile

    script:
    // mates go in as one comma-separated list: MetaPhlAn maps every read on its own
    def input_reads = fq_files instanceof List ? fq_files.join(',') : fq_files
    """
    # same reason as TRACS_ALIGN: the cores granted follow the memory request, not `cpus`
    CORES=\$(nproc)

    metaphlan ${input_reads} \\
        --input_type fastq \\
        --db_dir ${metaphlan_db} \\
        -x ${params.metaphlan_index} \\
        --offline \\
        --nproc \$CORES \\
        -s ${meta.id}.sam.bz2 \\
        --mapout ${meta.id}.mapout.bz2 \\
        -o ${meta.id}.metaphlan.tsv
    """
}

process SAMPLE2MARKERS {
    tag "$meta.id"
    publishDir "${params.outdir}/strainphlan/consensus_markers", mode: 'copy'

    input:
    tuple val(meta), path(sam)
    path(metaphlan_db)

    output:
    tuple val(meta), path("${meta.id}.json.bz2"), emit: markers

    script:
    """
    CORES=\$(nproc)

    sample2markers.py \\
        -i ${sam} \\
        -o . \\
        -d ${metaphlan_db}/${params.metaphlan_index}.pkl \\
        -n \$CORES
    """
}

process PHLAME_INDEX {
    tag "$species"

    // one small job that every sample depends on - not worth skipping silently
    errorStrategy 'terminate'

    input:
    tuple val(species), path(reference), path(classifier)

    output:
    tuple val(species), path("ref"), path(classifier), emit: indexed

    script:
    """
    # the fasta, its .fai and the bowtie2 index travel together as one directory
    mkdir ref
    cp -L ${reference} ref/reference.fasta
    samtools faidx ref/reference.fasta
    bowtie2-build -q --threads \$(nproc) ref/reference.fasta ref/reference
    """
}

// bowtie2 against one species' reference, then duplicate removal. Kept apart from the
// classify step because the two want opposite resources: this is a few minutes on many
// threads, classify is tens of minutes on a single core (measured Dec 2026 on 2-3 Gbp
// samples with 28-82x E. coli: ~4 min here, 14-27 min in classify, which sat on 16 billed
// threads using one when both ran as one job).
process PHLAME_ALIGN {
    tag "${meta.id}:${species}"
    publishDir "${params.outdir}/phlame/${species}", mode: 'copy', pattern: "*.flagstat.txt"

    input:
    tuple val(meta), path(fq_files), val(species), path(ref), path(classifier)

    output:
    tuple val(meta), val(species), path("${meta.id}.${species}.bam"), path("${meta.id}.${species}.bam.bai"), path(ref), path(classifier), emit: bam
    tuple val(meta), val(species), path("${meta.id}.${species}.flagstat.txt"), emit: flagstat

    script:
    def fq    = fq_files instanceof List ? fq_files : [fq_files]
    // bowtie2 settings and duplicate removal are the ones in PHLAME's own
    // snakemake_classify workflow
    def reads = fq.size() == 2 ? "-X 2000 --no-mixed --dovetail -1 ${fq[0]} -2 ${fq[1]}" : "-U ${fq[0]}"
    def out   = "${meta.id}.${species}"
    """
    set -o pipefail
    CORES=\$(nproc)

    # --no-unal: nearly all of a gut metagenome does not belong to this one species, and
    # writing those reads out would make the sort several times the work of the alignment.
    # markdup needs mate tags from fixmate, which in turn needs name-grouped input - bowtie2
    # output already is, so it is piped straight through.
    bowtie2 -p \$CORES --no-unal -x ${ref}/reference ${reads} 2> ${out}.bowtie2.log \\
        | samtools fixmate -m -u - - \\
        | samtools sort -@ 4 -m 512M -u - \\
        | samtools markdup -r -@ 4 - ${out}.bam
    samtools index ${out}.bam
    samtools flagstat ${out}.bam > ${out}.flagstat.txt
    cat ${out}.bowtie2.log
    """
}

process PHLAME_CLASSIFY {
    tag "${meta.id}:${species}"
    publishDir "${params.outdir}/phlame/${species}", mode: 'copy', pattern: "*.{csv,data}"

    input:
    tuple val(meta), val(species), path(bam), path(bai), path(ref), path(classifier)

    output:
    tuple val(meta), val(species), path("${meta.id}.${species}_frequencies.csv"), emit: frequencies
    tuple val(meta), val(species), path("${meta.id}.${species}_fitinfo.data")   , emit: data

    script:
    def out = "${meta.id}.${species}"
    // thresholds are the ones in PHLAME's own snakemake_classify workflow
    // seeded so a rerun reproduces the result; the attempt number is the seed so that a retry
    // after a sampler crash (see nextflow.config) does not repeat the same draw
    """
    export MPLCONFIGDIR="\$PWD/.mplconfig"

    phlame classify \\
        -i ${bam} \\
        -c ${classifier} \\
        -r ${ref}/reference.fasta \\
        -m bayesian \\
        --max_pi 0.35 --min_prob 0.5 --min_snps 10 \\
        --seed ${task.attempt} \\
        -o ${out}_frequencies.csv \\
        -p ${out}_fitinfo.data
    """
}
