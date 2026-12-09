include { resolveRelativeToProjectDir } from '../samplesheet_to_samples/main'

workflow SAMPLESHEET_TO_FASTQS {
    take:
    samplesheet

    main:
    lanes = Channel.fromPath(samplesheet, checkIfExists: true)
        .splitCsv(header: true, quote: '"')
        .toList()
        .map { rows -> fastqLanes(rows) }
        .flatMap { all -> all }
        .ifEmpty { error "Samplesheet produced zero FASTQ rows -- check that it has at least one data row below the header" }

    emit:
    lanes // [ meta, reads ]
}

def samplesheetEntry(Object path) {
    def header = toPath(path).withReader { it.readLine() }?.tokenize(',')*.trim() ?: []
    def fastq = 'fastq_1' in header
    def alignment = 'alignment' in header
    if (fastq && alignment) error "Samplesheet ${path} has both FASTQ and alignment columns; use one entry point per run"
    if (!fastq && !alignment) error "Samplesheet ${path} has neither a 'fastq_1' nor an 'alignment' column"
    if (fastq) return 'fastq'
    // An alignment without a recal_table column is already recalibrated: quantize only.
    'recal_table' in header ? 'alignment' : 'quantize'
}

def flowcellFromFastq(Object path) {
    def f = toPath(path)
    def line = f.withInputStream { is ->
        def stream = f.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(is) : is
        new BufferedReader(new InputStreamReader(stream)).readLine()
    }
    def fields = line?.startsWith('@') ? line.substring(1).tokenize(' ')[0].tokenize(':') : []
    fields.size() >= 7 ? fields[2] : 'unknown'
}

// A row is one lane: a pair (fastq_1 and fastq_2), single-end reads (fastq_1 alone), unpaired reads in
// fastq_singleton, or a pair together with fastq_singleton. A row with a pair and a singleton gives two lanes.
// The lane column is optional. With it blank, a sample's lanes are numbered from 0, pairs first and then
// single-end reads, each in path order, so a sample's read-group IDs do not depend on the other samples in the run.
def fastqLanes(List rows) {
    def problems = []
    def units = []
    rows.eachWithIndex { row, i ->
        def n = i + 1
        def sample = cell(row.sample)
        def r1 = cell(row.fastq_1)
        def r2 = cell(row.fastq_2)
        def se = cell(row.fastq_singleton)
        def lane = cell(row.lane)
        // A writer that holds a blank-able integer column as a float gives 0.0 and 1.0.
        def status = ['0': 0, '0.0': 0, '1': 1, '1.0': 1][cell(row.status) ?: '0']
        if (!sample) { problems << "FASTQ samplesheet row ${n} missing 'sample'"; return }
        if (!cell(row.patient)) problems << "FASTQ samplesheet row '${sample}' missing 'patient'"
        if (status == null) { problems << "FASTQ samplesheet row '${sample}': status must be 0 or 1, got '${cell(row.status)}'"; return }
        if (r2 && !r1) { problems << "FASTQ samplesheet row '${sample}' has 'fastq_2' but no 'fastq_1'"; return }
        if (!r1 && !se) { problems << "FASTQ samplesheet row '${sample}' has no FASTQ (set 'fastq_1', or 'fastq_singleton')"; return }
        if (r1 && !r2 && se) {
            problems << "FASTQ samplesheet row '${sample}' has 'fastq_1' without 'fastq_2' and also 'fastq_singleton'; give a pair with a singleton, or one single-end file in either column"
            return
        }
        def base = [sample: sample, patient: cell(row.patient), status: status]
        if (r1) units << base + [lane: lane, reads: r2 ? [r1, r2] : [r1]]
        if (se) units << base + [lane: lane && r1 ? "${lane}_singleton".toString() : lane, reads: [se]]
    }
    if (problems) error problems.join('\n')

    def files = units.collectMany { it.reads }
    files.countBy { it }.findAll { _f, c -> c > 1 }.each { f, c -> problems << "${f} is listed ${c} times" }
    units.groupBy { it.sample }.each { sample, own ->
        if (own.collect { it.patient }.unique().size() > 1) problems << "Sample '${sample}' has more than one patient"
        if (own.collect { it.status }.unique().size() > 1) problems << "Sample '${sample}' has more than one status"
        def given = own.count { it.lane }
        if (given != 0 && given != own.size()) problems << "Sample '${sample}' has lane set on some rows and blank on others; set it on all or none"
    }
    if (problems) error problems.join('\n')

    def numbered = units.groupBy { it.sample }.collectMany { sample, own ->
        if (own.every { it.lane }) return own
        def ordered = own.sort(false) { a, b ->
            def kind = (a.reads.size() == 2 ? 0 : 1) <=> (b.reads.size() == 2 ? 0 : 1)
            kind != 0 ? kind : a.reads[0] <=> b.reads[0]
        }
        ordered.indexed().collect { k, u -> u + [lane: k.toString()] }
    }
    numbered.groupBy { it.sample }.each { sample, own ->
        own.countBy { it.lane }.findAll { _lane, c -> c > 1 }.each { lane, _c ->
            error "Sample '${sample}' has lane '${lane}' more than once"
        }
    }
    def nLanes = numbered.countBy { it.sample }
    numbered.collect { u ->
        def reads = u.reads.collect { file(resolveRelativeToProjectDir(it), checkIfExists: true) }
        def unit = "${flowcellFromFastq(reads[0])}.${u.sample}.${u.lane}"
        def rg = "@RG\\tID:${unit}\\tPU:${unit}\\tSM:${u.patient}_${u.sample}\\tLB:${u.sample}\\tPL:${params.seq_platform}".toString()
        def meta = [id: "${u.sample}_${u.lane}".toString(), sample: u.sample, patient: u.patient, status: u.status,
                    lane: u.lane, single_end: reads.size() == 1, read_group: rg, n_lanes: nLanes[u.sample]]
        [meta, reads]
    }
}

def cell(Object value) {
    def s = value?.toString()?.trim()
    s ? s : null
}

def toPath(Object p) {
    p instanceof CharSequence ? file(p.toString()) : p
}
