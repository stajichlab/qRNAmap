// Unit tests of site/sra/sra.js (the public-data page): queries, parsing of ENA and NCBI answers, samples.tsv and the
// download script. Node only; the fixtures are shortened copies of real ENA / NCBI answers (Rhodotorula mucilaginosa).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { execFileSync, spawn } from 'node:child_process';
import { mkdtempSync, mkdirSync, writeFileSync, readFileSync, existsSync, symlinkSync, chmodSync, readdirSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import * as sra from '../../../site/sra/sra.js';

const ENA_TSV = [
  sra.RUN_FIELDS.join('\t'),
  ['SRR11625203', 'PRJNA628936', 'SRP256010', 'Transcriptome analysis of R. mucilaginosa induced by chitosan', 'SAMN14755113', 'YB-1',
    'Rhodotorula mucilaginosa incubated with chitosan', 'HiSeq X Ten sequencing', 'Rhodotorula mucilaginosa', '5537', '', 'PAIRED',
    'RNA-Seq', 'TRANSCRIPTOMIC', 'ILLUMINA', 'HiSeq X Ten', '28073058', '8421917400',
    'ftp.sra.ebi.ac.uk/vol1/fastq/SRR116/003/SRR11625203/SRR11625203_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR116/003/SRR11625203/SRR11625203_2.fastq.gz',
    '1840660939;1889034956', '1dd8479297f9b6c2f1dfdab6f70602e2;9fee3ac8c663f38bb3e73bc058b7753b', '2020-05-01'].join('\t'),
  ['SRR10662856', 'PRJNA594741', 'SRP237000', 'Transcriptome Sequencing of Rhodotorula mucilaginosa', 'SAMN13528355', 'GSM4213363',
    'PAT-Y', 'GSM4213363: PAT-Y', 'Rhodotorula mucilaginosa', '5537', '', 'SINGLE', 'RNA-Seq', 'TRANSCRIPTOMIC', 'ILLUMINA',
    'Illumina HiSeq 2000', '9353170', '2338292500', 'ftp.sra.ebi.ac.uk/vol1/fastq/SRR106/056/SRR10662856/SRR10662856.fastq.gz',
    '636980024', 'aaaa8479297f9b6c2f1dfdab6f70602e', '2020-01-01'].join('\t'),
].join('\n') + '\n';

test('the form gives an ENA query: taxon tree, RNA-seq, platform, layout, studies and words', () => {
  assert.equal(sra.enaQuery({ taxon: '5537', rnaOnly: true, platform: 'ILLUMINA', layout: 'PAIRED' }),
    'tax_tree(5537) AND library_source="TRANSCRIPTOMIC" AND instrument_platform="ILLUMINA" AND library_layout="PAIRED"');
  assert.equal(sra.enaQuery({ taxon: '5537', subtaxa: false, rnaOnly: false }), 'tax_eq(5537)');
  assert.equal(sra.enaQuery({ taxon: 'Rhodotorula "x"', rnaOnly: false }), 'scientific_name="Rhodotorula x"');
  assert.equal(sra.enaQuery({ rnaOnly: false, study: 'PRJNA628936, srp256010' }),
    '(study_accession="PRJNA628936" OR secondary_study_accession="SRP256010")');
  assert.equal(sra.enaQuery({ rnaOnly: false, text: 'chitosan' }),
    '(study_title="*chitosan*" OR sample_title="*chitosan*" OR experiment_title="*chitosan*")');
  assert.equal(sra.enaQuery({ rnaOnly: false }), '');
});

test('an NCBI search address gives its query term; a bare query or accession is kept', () => {
  const url = 'https://www.ncbi.nlm.nih.gov/sra?term=%28%22Rhodotorula%22%5BOrganism%5D%20OR%20Rhodotorula%5BAll%20Fields%5D%29%20AND%20%22Rhodotorula%20mucilaginosa%22%5Borgn%5D%20AND%20%22biomol%20rna%22%5BProperties%5D&cmd=DetailsSearch';
  assert.equal(sra.ncbiTerm(url), '("Rhodotorula"[Organism] OR Rhodotorula[All Fields]) AND "Rhodotorula mucilaginosa"[orgn] AND "biomol rna"[Properties]');
  assert.equal(sra.ncbiTerm('https://www.ncbi.nlm.nih.gov/Traces/study/?acc=PRJNA628936'), 'PRJNA628936');
  assert.equal(sra.ncbiTerm('  GSE149999 '), 'GSE149999');
});

test('ENA rows become runs with https FASTQ files, sizes and MD5s; mates and local names follow the layout', () => {
  const runs = sra.parseTsv(ENA_TSV).map(sra.runFromEna);
  assert.equal(runs.length, 2);
  const [paired, single] = runs;
  assert.equal(paired.files[0].url, 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR116/003/SRR11625203/SRR11625203_1.fastq.gz');
  assert.equal(paired.files[1].bytes, 1889034956);
  assert.equal(paired.files[1].md5, '9fee3ac8c663f38bb3e73bc058b7753b');
  assert.deepEqual(sra.localNames(paired), { fastq1: 'SRR11625203_1.fastq.gz', fastq2: 'SRR11625203_2.fastq.gz' });
  assert.deepEqual(sra.localNames(single), { fastq1: 'SRR10662856.fastq.gz', fastq2: '' });
  assert.equal(sra.mates(single).fastq2, null);
  assert.equal(sra.byStudy(runs).length, 2);
});

test('NCBI RunInfo CSV (quoted fields, repeated header) is read; a run not in ENA is named as fasterq-dump writes it', () => {
  const csv = 'Run,ReleaseDate,spots,bases,LibraryLayout,Platform,Model,BioProject,BioSample,ScientificName,SampleName\n' +
    'SRR41232284,2026-11-01 10:00:00,12501725,3750517500,PAIRED,ILLUMINA,"NovaSeq, X",PRJNA1544088,SAMN64208731,Rhodotorula mucilaginosa,"RM ""1"""\n' +
    'Run,ReleaseDate,spots,bases,LibraryLayout,Platform,Model,BioProject,BioSample,ScientificName,SampleName\n';
  const rows = sra.parseCsv(csv);
  assert.equal(rows.length, 1);
  assert.equal(rows[0].Model, 'NovaSeq, X');
  assert.equal(rows[0].SampleName, 'RM "1"');
  const run = sra.runFromRunInfo(rows[0]);
  assert.equal(run.inEna, false);
  assert.deepEqual(sra.localNames(run), { fastq1: 'SRR41232284_1.fastq.gz', fastq2: 'SRR41232284_2.fastq.gz' });
});

test('NCBI RunInfo without a header line (as E-utilities sends it now) is read by column position', () => {
  const line = 'SRR41232284,2026-10-17 09:51:49,2026-10-17 09:48:38,12501725,3750517500,12501725,300,1035,,https://x,SRX1,lib,RNA-Seq,cDNA,TRANSCRIPTOMIC,PAIRED,0,0,ILLUMINA,NovaSeq 6000,SRP1,PRJNA1544088,,1,SRS1,SAMN64208731,simple,5537,Rhodotorula mucilaginosa,RM1,,,,,,,,,,,,UCR,SRA1,,public,H,H';
  const rows = sra.parseRunInfo(`${line}\n${line.replace('SRR41232284', 'SRR41232283')}\n`);
  assert.deepEqual(rows.map((r) => r.Run), ['SRR41232284', 'SRR41232283']);
  const run = sra.runFromRunInfo(rows[0]);
  assert.equal(run.study, 'PRJNA1544088');
  assert.equal(run.sample, 'SAMN64208731');
  assert.equal(run.layout, 'PAIRED');
  assert.equal(run.instrument, 'NovaSeq 6000');
  assert.equal(sra.parseRunInfo(`${sra.RUNINFO_COLUMNS.join(',')}\n${line}\n`).length, 1); // with a header too
});

test('BioSample XML gives attributes per sample; empty values are dropped; columns are the attributes that differ', () => {
  const xml = `<BioSampleSet><BioSample access="public" id="1" accession="SAMN14755113"><Description><Title>Chitosan 1</Title></Description><Attributes>
    <Attribute attribute_name="treatment" harmonized_name="treatment" display_name="treatment">chitosan</Attribute>
    <Attribute attribute_name="replicate">biological replicate 1</Attribute>
    <Attribute attribute_name="geo_loc_name" harmonized_name="geo_loc_name">China</Attribute>
    <Attribute attribute_name="temp" harmonized_name="temp">not applicable</Attribute></Attributes></BioSample>
    <BioSample accession="SAMN14755111"><Attributes><Attribute attribute_name="treatment" harmonized_name="treatment">control &amp; mock</Attribute>
    <Attribute attribute_name="replicate">biological replicate 2</Attribute><Attribute attribute_name="geo_loc_name" harmonized_name="geo_loc_name">China</Attribute></Attributes></BioSample></BioSampleSet>`;
  const attrs = sra.biosampleAttributes(xml);
  assert.deepEqual(attrs.SAMN14755113, { treatment: 'chitosan', replicate: 'biological replicate 1', geo_loc_name: 'China', title: 'Chitosan 1' });
  assert.equal(attrs.SAMN14755111.treatment, 'control & mock');
  const runs = [{ run: 'A', sample: 'SAMN14755113' }, { run: 'B', sample: 'SAMN14755111' }];
  assert.deepEqual(sra.usefulAttributes(runs, attrs), ['replicate', 'treatment']); // geo_loc_name is the same for both; title only once
});

test('sample names are safe and unique; samples.tsv has the folder and the covariate columns', () => {
  const runs = sra.parseTsv(ENA_TSV).map(sra.runFromEna);
  runs[1].sampleTitle = runs[0].sampleTitle;
  assert.deepEqual(sra.sampleNames(runs, 'title'), ['Rhodotorula_mucilaginosa_incubated_with_chitosan', 'Rhodotorula_mucilaginosa_incubated_with_chitosan_2']);
  const names = sra.sampleNames(runs, 'run');
  const tsv = sra.samplesTsv(runs, names, [{ name: 'condition', values: { SRR11625203: 'chitosan', SRR10662856: 'control\twith tab' } }], '/reads/rm');
  assert.equal(tsv, 'sample\tfastq1\tfastq2\tcondition\n' +
    'SRR11625203\t/reads/rm/SRR11625203_1.fastq.gz\t/reads/rm/SRR11625203_2.fastq.gz\tchitosan\n' +
    'SRR10662856\t/reads/rm/SRR10662856.fastq.gz\t\tcontrol_with_tab\n');
  const meta = sra.metadataTsv(runs, { SAMN14755113: { treatment: 'chitosan' } });
  assert.match(meta.split('\n')[0], /\tbiosample_treatment\tfastq_urls\tfastq_md5$/);
});

// The generated script runs with a PATH that holds only the system tools and `extra` (stub SRA tools, aria2c), so the
// result does not depend on what happens to be installed.
function makeCleanSystemPath() {
  const cleanDir = mkdtempSync(join(tmpdir(), 'sra-syspath-'));
  for (const dir of ['/usr/local/bin', '/usr/bin', '/bin', '/usr/sbin', '/sbin']) {
    if (!existsSync(dir)) continue;
    try {
      for (const file of readdirSync(dir)) {
        if (file === 'aria2c') continue;
        const target = join(cleanDir, file);
        if (!existsSync(target)) {
          try {
            symlinkSync(join(dir, file), target);
          } catch (_) {}
        }
      }
    } catch (_) {}
  }
  return cleanDir;
}
const SYSTEM_PATH = makeCleanSystemPath();
const runScript = (script, args, env = {}) => execFileSync('bash', [script, ...args],
  { encoding: 'utf8', stdio: 'pipe', env: { HOME: process.env.HOME, PATH: SYSTEM_PATH, ...env } });
const md5 = (p) => createHash('md5').update(readFileSync(p)).digest('hex');

/** Two mate files under dir/src, and the run that lists them at `base` (a file:// or http:// address of src). */
function fixtureRun(dir, base, acc = 'SRRX') {
  const src = join(dir, 'src');
  mkdirSync(src, { recursive: true });
  const body = '@r1\nACGT\n+\nIIII\n';
  writeFileSync(join(src, `${acc}_1.fastq.gz`), body.repeat(1000));
  writeFileSync(join(src, `${acc}_2.fastq.gz`), body.repeat(1200));
  return {
    run: acc, layout: 'PAIRED', inEna: true, files: [`${acc}_1.fastq.gz`, `${acc}_2.fastq.gz`].map((n) => ({
      url: `${base}/${n}`, name: n, bytes: readFileSync(join(src, n)).length, md5: md5(join(src, n)),
    })),
  };
}

test('the download script (curl) downloads and MD5-checks each file, skips finished ones, and removes a bad one', () => {
  const dir = mkdtempSync(join(tmpdir(), 'sra-script-'));
  const run = fixtureRun(dir, `file://${join(dir, 'src')}`);
  writeFileSync(join(dir, 'download.sh'), sra.downloadScript([run]));
  execFileSync('bash', ['-n', join(dir, 'download.sh')]);
  const out = join(dir, 'reads');
  const first = runScript(join(dir, 'download.sh'), [out], { METHOD: 'curl' });
  assert.match(first, /ENA files with curl/);
  assert.match(first, /ok {3}SRRX_1\.fastq\.gz\n/);
  assert.equal(md5(join(out, 'SRRX_2.fastq.gz')), run.files[1].md5);
  assert.equal(existsSync(join(out, 'SRRX_2.fastq.gz.part')), false);
  assert.match(runScript(join(dir, 'download.sh'), [out], { METHOD: 'curl' }), /SRRX_1\.fastq\.gz \(already here\)/);
  // METHOD=auto without aria2c on the PATH is curl.
  assert.match(runScript(join(dir, 'download.sh'), [out]), /ENA files with curl/);
  const bad = sra.downloadScript([{ ...run, files: [{ ...run.files[0], name: 'BAD_1.fastq.gz', md5: '0'.repeat(32) }, { ...run.files[1], name: 'BAD_2.fastq.gz' }] }]);
  writeFileSync(join(dir, 'bad.sh'), bad);
  assert.throws(() => runScript(join(dir, 'bad.sh'), [out], { METHOD: 'curl' }), /FAIL BAD_1\.fastq\.gz: MD5 does not match/);
  assert.equal(existsSync(join(out, 'BAD_1.fastq.gz')), false);
  assert.equal(existsSync(join(out, 'BAD_2.fastq.gz')), true); // the other file of the run is fine
  assert.throws(() => runScript(join(dir, 'download.sh'), [out], { METHOD: 'nope' }), /METHOD must be/);
});

test('the download script with aria2c: several connections, MD5 checked, finished files skipped, a bad file removed', async (t) => {
  const aria2c = ['/usr/bin/aria2c', '/usr/local/bin/aria2c', process.env.ARIA2C].find((p) => p && existsSync(p));
  if (!aria2c) {
    if (process.env.QRNAMAP_REQUIRE_TOOLS === '1') assert.fail('aria2c is required (QRNAMAP_REQUIRE_TOOLS=1)');
    t.skip('no aria2c');
    return;
  }
  const dir = mkdtempSync(join(tmpdir(), 'sra-aria-'));
  const bin = join(dir, 'bin');
  mkdirSync(bin);
  symlinkSync(aria2c, join(bin, 'aria2c'));
  // A file server in another process (execFileSync blocks this one), with Range support so aria2c can split the files.
  const server = spawn('python3', ['-c', `
import http.server, os, re, sys
class H(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a): pass
    def send_head(self):
        path = self.translate_path(self.path); size = os.path.getsize(path)
        m = re.match(r'bytes=(\\d+)-(\\d*)', self.headers.get('Range', ''))
        if not m: return super().send_head()
        a = int(m.group(1)); b = int(m.group(2) or size - 1)
        f = open(path, 'rb'); f.seek(a); self.send_response(206)
        self.send_header('Content-Range', f'bytes {a}-{b}/{size}'); self.send_header('Content-Length', str(b - a + 1))
        self.send_header('Accept-Ranges', 'bytes'); self.end_headers(); self.wfile.write(f.read(b - a + 1)); f.close(); return None
os.chdir(sys.argv[1]); s = http.server.ThreadingHTTPServer(('127.0.0.1', 0), H); print(s.server_address[1], flush=True); s.serve_forever()
`, join(dir, 'src')], { stdio: ['ignore', 'pipe', 'inherit'] });
  t.after(() => server.kill());
  mkdirSync(join(dir, 'src'), { recursive: true });
  const port = await new Promise((res) => server.stdout.once('data', (d) => res(String(d).trim())));
  const run = fixtureRun(dir, `http://127.0.0.1:${port}`);
  writeFileSync(join(dir, 'download.sh'), sra.downloadScript([run]));
  const out = join(dir, 'reads');
  const env = { PATH: `${bin}:${SYSTEM_PATH}`, CONN: '4' };
  const first = runScript(join(dir, 'download.sh'), [out], env); // METHOD=auto finds aria2c
  assert.match(first, /ENA files with aria2c \(4 at a time, 4 connections each\)/);
  assert.equal(md5(join(out, 'SRRX_1.fastq.gz')), run.files[0].md5);
  assert.equal(md5(join(out, 'SRRX_2.fastq.gz')), run.files[1].md5);
  assert.match(runScript(join(dir, 'download.sh'), [out], env), /SRRX_2\.fastq\.gz \(already here\)/);
  const bad = sra.downloadScript([{ ...run, files: [{ ...run.files[0], name: 'BAD_1.fastq.gz', md5: '0'.repeat(32) }, run.files[1]] }]);
  writeFileSync(join(dir, 'bad.sh'), bad);
  assert.throws(() => runScript(join(dir, 'bad.sh'), [out], env), /FAIL BAD_1\.fastq\.gz: MD5 does not match \(removed/);
  assert.equal(existsSync(join(out, 'BAD_1.fastq.gz')), false);
  assert.equal(existsSync(join(out, 'BAD_1.fastq.gz.aria2')), false);
});

test('runs from NCBI: parallel-fastq-dump first, then fasterq-dump, then fastq-dump; files named as in samples.tsv', () => {
  const dir = mkdtempSync(join(tmpdir(), 'sra-tools-'));
  const bin = join(dir, 'bin');
  mkdirSync(bin);
  const log = join(dir, 'tools.log');
  // Stubs that write what each tool writes: parallel-fastq-dump --split-files names a single-end run R_1; fasterq-dump
  // writes plain FASTQ; a run whose accession ends in P is paired.
  const stub = (name, body) => { writeFileSync(join(bin, name), `#!/bin/bash\necho "${name} $*" >> ${log}\n${body}\n`); chmodSync(join(bin, name), 0o755); };
  const args = 'while [ $# -gt 0 ]; do case "$1" in --outdir) out="$2"; shift;; --sra-id) run="$2"; shift;; --tmpdir|--threads) shift;; --*) ;; *) run="$1";; esac; shift; done';
  stub('parallel-fastq-dump', `${args}\ncase "$run" in *P) echo a | gzip > "$out/\${run}_1.fastq.gz"; echo b | gzip > "$out/\${run}_2.fastq.gz";; *) echo s | gzip > "$out/\${run}_1.fastq.gz";; esac`);
  stub('fasterq-dump', `while [ $# -gt 0 ]; do case "$1" in --outdir) out="$2"; shift;; --temp|--threads) shift;; --*) ;; *) run="$1";; esac; shift; done\ncase "$run" in *P) echo a > "$out/\${run}_1.fastq"; echo b > "$out/\${run}_2.fastq";; *) echo s > "$out/\${run}.fastq";; esac`);
  stub('fastq-dump', `${args}\ncase "$run" in *P) echo a | gzip > "$out/\${run}_1.fastq.gz"; echo b | gzip > "$out/\${run}_2.fastq.gz";; *) echo s | gzip > "$out/\${run}.fastq.gz";; esac`);
  const runs = [{ run: 'SRR1P', layout: 'PAIRED', files: [], inEna: false }, { run: 'SRR2S', layout: 'SINGLE', files: [], inEna: false }];
  writeFileSync(join(dir, 'download.sh'), sra.downloadScript(runs));
  for (const tool of ['auto', 'fasterq-dump', 'fastq-dump']) {
    const out = join(dir, `reads-${tool}`);
    const text = runScript(join(dir, 'download.sh'), [out], { PATH: `${bin}:${SYSTEM_PATH}`, SRA_TOOL: tool, THREADS: '2' });
    const used = tool === 'auto' ? 'parallel-fastq-dump' : tool;
    assert.match(text, new RegExp(`ok {3}SRR1P \\(${used}\\)`));
    for (const f of ['SRR1P_1.fastq.gz', 'SRR1P_2.fastq.gz', 'SRR2S.fastq.gz']) assert.ok(existsSync(join(out, f)), `${tool}: ${f}`);
    assert.equal(existsSync(join(out, 'SRR2S_1.fastq.gz')), false);
    assert.equal(existsSync(join(out, 'SRR1P.tmp')), false);
    execFileSync('gzip', ['-t', join(out, 'SRR2S.fastq.gz')]);
    assert.match(runScript(join(dir, 'download.sh'), [out], { PATH: `${bin}:${SYSTEM_PATH}`, SRA_TOOL: tool }), /ok {3}SRR1P \(already here\)/);
  }
  assert.match(readFileSync(log, 'utf8'), /parallel-fastq-dump --sra-id SRR1P --threads 2 --split-files --gzip/);
  // No SRA tool at all: a clear failure.
  assert.throws(() => runScript(join(dir, 'download.sh'), [join(dir, 'none')]), /FAIL SRR1P: no SRA tool/);
  // METHOD=sra takes ENA runs from NCBI too.
  const both = sra.downloadScript([{ ...fixtureRun(dir, 'file:///x', 'SRR3P') }, runs[1]]);
  assert.match(both, /^SRR3P PAIRED 1$/m);
  writeFileSync(join(dir, 'both.sh'), both);
  const text = runScript(join(dir, 'both.sh'), [join(dir, 'reads-sra')], { PATH: `${bin}:${SYSTEM_PATH}`, METHOD: 'sra' });
  assert.match(text, /ok {3}SRR3P \(parallel-fastq-dump\)/);
  assert.doesNotMatch(text, /ENA files/);
});
