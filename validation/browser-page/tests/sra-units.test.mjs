// Unit tests of site/sra/sra.js (the public-data page): queries, parsing of ENA and NCBI answers, samples.tsv and the
// download script. Node only; the fixtures are shortened copies of real ENA / NCBI answers (Rhodotorula mucilaginosa).
import { test } from 'node:test';
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { mkdtempSync, writeFileSync, readFileSync, existsSync } from 'node:fs';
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
    'SRR10662856\t/reads/rm/SRR10662856.fastq.gz\t\tcontrol with tab\n');
  const meta = sra.metadataTsv(runs, { SAMN14755113: { treatment: 'chitosan' } });
  assert.match(meta.split('\n')[0], /\tbiosample_treatment\tfastq_urls\tfastq_md5$/);
});

test('the download script is valid bash, downloads and MD5-checks each file, skips finished ones, and lists fasterq-dump runs', () => {
  const dir = mkdtempSync(join(tmpdir(), 'sra-script-'));
  const src = join(dir, 'src');
  execFileSync('mkdir', ['-p', src]);
  const body = '@r1\nACGT\n+\nIIII\n';
  writeFileSync(join(src, 'SRRX_1.fastq.gz'), body);
  writeFileSync(join(src, 'SRRX_2.fastq.gz'), body + body);
  const md5 = (p) => createHash('md5').update(readFileSync(p)).digest('hex');
  const run = {
    run: 'SRRX', layout: 'PAIRED', inEna: true, files: ['SRRX_1.fastq.gz', 'SRRX_2.fastq.gz'].map((n) => ({
      url: `file://${join(src, n)}`, name: n, bytes: readFileSync(join(src, n)).length, md5: md5(join(src, n)),
    })),
  };
  const script = sra.downloadScript([run]);
  writeFileSync(join(dir, 'download.sh'), script);
  execFileSync('bash', ['-n', join(dir, 'download.sh')]);
  const out = join(dir, 'reads');
  const first = execFileSync('bash', [join(dir, 'download.sh'), out], { encoding: 'utf8' });
  assert.match(first, /ok {3}SRRX_1\.fastq\.gz\n/);
  assert.equal(md5(join(out, 'SRRX_2.fastq.gz')), run.files[1].md5);
  assert.equal(existsSync(join(out, 'SRRX_2.fastq.gz.part')), false);
  const again = execFileSync('bash', [join(dir, 'download.sh'), out], { encoding: 'utf8' });
  assert.match(again, /SRRX_1\.fastq\.gz \(already here\)/);
  // A wrong MD5 fails and leaves no file.
  const bad = sra.downloadScript([{ ...run, files: [{ ...run.files[0], name: 'BAD_1.fastq.gz', md5: '0'.repeat(32) }, { ...run.files[1], name: 'BAD_2.fastq.gz' }] }]);
  writeFileSync(join(dir, 'bad.sh'), bad);
  assert.throws(() => execFileSync('bash', [join(dir, 'bad.sh'), out], { stdio: 'pipe' }));
  assert.equal(existsSync(join(out, 'BAD_1.fastq.gz')), false);
  // A run that ENA does not have yet goes to fasterq-dump.
  const withSra = sra.downloadScript([run, { run: 'SRR41232284', layout: 'PAIRED', files: [], inEna: false }]);
  assert.match(withSra, /fasterq-dump --split-3 SRR41232284/);
  assert.match(withSra, /1 runs with fasterq-dump/);
});
