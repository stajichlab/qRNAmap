// Browser tests of the public-data page (site/sra/). ENA and NCBI are answered by fixtures (page.route), so the tests do
// not depend on the archives; validation of the real answers is in sra-units.test.mjs and the live check in the PR.
//   DIST=<absolute path of dist-site> ENGINE=chromium|firefox|webkit node --test validation/browser-page/tests/sra.test.mjs
import { test, before, after } from 'node:test';
import assert from 'node:assert/strict';
import http from 'node:http';
import { readFileSync, statSync, existsSync } from 'node:fs';
import { join, resolve, extname, dirname } from 'node:path';
import { fileURLToPath } from 'node:url';
import { chromium, firefox, webkit } from 'playwright';
import { RUN_FIELDS, RUNINFO_COLUMNS } from '../../../site/sra/sra.js';

const here = dirname(fileURLToPath(import.meta.url));
const root = resolve(process.env.DIST || resolve(here, '../../../dist-site'));
const ENGINE = process.env.ENGINE || 'chromium';

const TYPES = { '.html': 'text/html', '.js': 'text/javascript', '.css': 'text/css', '.wasm': 'application/wasm', '.json': 'application/json' };
const server = http.createServer((req, res) => {
  const path = decodeURIComponent(new URL(req.url, 'http://x').pathname);
  let file = resolve(join(root, path));
  if (!file.startsWith(root)) { res.writeHead(403).end(); return; }
  if (existsSync(file) && statSync(file).isDirectory()) file = join(file, 'index.html');
  if (!existsSync(file)) { res.writeHead(404).end('not found'); return; }
  res.writeHead(200, { 'content-type': TYPES[extname(file)] ?? 'application/octet-stream', 'cache-control': 'no-store' }).end(readFileSync(file));
});

let browser;
let base;
before(async () => {
  assert.ok(existsSync(join(root, 'sra/index.html')), `no dist-site/sra at ${root}: run scripts/build-site.sh`);
  await new Promise((r) => server.listen(0, '127.0.0.1', r));
  base = `http://127.0.0.1:${server.address().port}`;
  browser = await { chromium, firefox, webkit }[ENGINE].launch();
});
after(async () => {
  await browser?.close();
  server.close();
});

// Four runs of the chitosan study (PRJNA628936) and one of another study.
const run = (acc, alias, title, sample, study = 'PRJNA628936', studyTitle = 'Chitosan and R. mucilaginosa') => {
  const v = {
    run_accession: acc, study_accession: study, secondary_study_accession: 'SRP1', study_title: studyTitle, sample_accession: sample,
    sample_alias: alias, sample_title: title, experiment_title: 'HiSeq X Ten sequencing', scientific_name: 'Rhodotorula mucilaginosa',
    tax_id: '5537', strain: '', library_layout: 'PAIRED', library_strategy: 'RNA-Seq', library_source: 'TRANSCRIPTOMIC',
    instrument_platform: 'ILLUMINA', instrument_model: 'HiSeq X Ten', read_count: '28073058', base_count: '8421917400',
    fastq_ftp: `ftp.sra.ebi.ac.uk/vol1/fastq/x/${acc}/${acc}_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/x/${acc}/${acc}_2.fastq.gz`,
    fastq_bytes: '1000000000;1100000000', fastq_md5: `${'a'.repeat(32)};${'b'.repeat(32)}`, first_public: '2020-05-01',
  };
  return RUN_FIELDS.map((f) => v[f] ?? '').join('\t');
};
const ENA_TSV = [RUN_FIELDS.join('\t'),
  run('SRR11625205', 'YA-1', 'R. mucilaginosa', 'SAMN1'), run('SRR11625204', 'YA-2', 'R. mucilaginosa', 'SAMN2'),
  run('SRR11625203', 'YB-1', 'R. mucilaginosa with chitosan', 'SAMN3'), run('SRR11625202', 'YB-2', 'R. mucilaginosa with chitosan', 'SAMN4'),
  run('SRR10662856', 'PAT-Y', 'PAT-Y', 'SAMN5', 'PRJNA594741', 'Patulin stress')].join('\n') + '\n';
const attr = (name, value) => `<Attribute attribute_name="${name}" harmonized_name="${name}">${value}</Attribute>`;
const BIOSAMPLE_XML = '<BioSampleSet>' + [['SAMN1', 'control', 1], ['SAMN2', 'control', 2], ['SAMN3', 'chitosan', 1], ['SAMN4', 'chitosan', 2], ['SAMN5', 'patulin', 1]]
  .map(([acc, t, rep]) => `<BioSample accession="${acc}"><Attributes>${attr('treatment', t)}${attr('replicate', `rep ${rep}`)}${attr('geo_loc_name', 'China')}</Attributes></BioSample>`).join('') + '</BioSampleSet>';

async function open(t) {
  const ctx = await browser.newContext({ acceptDownloads: true });
  t.after(() => ctx.close());
  const page = await ctx.newPage();
  const errors = [];
  const asked = [];
  page.on('pageerror', (e) => errors.push(e.message));
  await page.route('https://www.ebi.ac.uk/ena/portal/api/count**', (r) => r.fulfill({ body: 'count\n5\n', headers: { 'access-control-allow-origin': '*' } }));
  await page.route('https://www.ebi.ac.uk/ena/portal/api/search', (r) => {
    asked.push(new URLSearchParams(r.request().postData()).get('query'));
    const q = asked.at(-1);
    // The NCBI path asks ENA for its run list: answer with the runs asked for, less SRR41232284 (not in ENA yet).
    const lines = ENA_TSV.trim().split('\n');
    const body = q.startsWith('run_accession=') ? [lines[0], ...lines.slice(1).filter((l) => q.includes(l.split('\t')[0]))].join('\n') + '\n' : ENA_TSV;
    return r.fulfill({ body, headers: { 'access-control-allow-origin': '*' } });
  });
  await page.route('https://www.ebi.ac.uk/ena/taxonomy/**', (r) => r.fulfill({ body: '[]', headers: { 'access-control-allow-origin': '*' } }));
  await page.route('https://eutils.ncbi.nlm.nih.gov/**', (r) => {
    const url = r.request().url();
    const h = { 'access-control-allow-origin': '*' };
    if (url.includes('esearch.fcgi')) return r.fulfill({ headers: h, body: JSON.stringify({ esearchresult: { count: '3', webenv: 'W', querykey: '1', idlist: [] } }) });
    if (r.request().method() === 'POST') return r.fulfill({ headers: h, body: BIOSAMPLE_XML });
    // RunInfo as E-utilities sends it: no header line.
    const row = (acc, sample) => RUNINFO_COLUMNS.map((c) => ({ Run: acc, LibraryLayout: 'PAIRED', Platform: 'ILLUMINA', BioProject: 'PRJNA628936', BioSample: sample, ScientificName: 'Rhodotorula mucilaginosa' })[c] ?? '').join(',');
    return r.fulfill({ headers: h, body: [row('SRR11625203', 'SAMN3'), row('SRR11625202', 'SAMN4'), row('SRR41232284', 'SAMN9')].join('\n') + '\n' });
  });
  await page.goto(`${base}/sra/`);
  await page.waitForSelector('body[data-ready="1"]', { timeout: 30_000 });
  return { page, errors, asked };
}

test('a form search lists the runs by study; a chosen study gets BioSample columns and a valid samples.tsv and download.sh', async (t) => {
  const { page, errors, asked } = await open(t);
  await page.fill('#q-taxon', '5537');
  await page.click('#btn-search-ena');
  await page.waitForSelector('#sra-runs:not([hidden])');
  assert.match(asked[0], /^tax_tree\(5537\) AND library_source="TRANSCRIPTOMIC" AND instrument_platform="ILLUMINA"$/);
  assert.match(await page.textContent('#search-status'), /^5 runs in 2 studies/);
  // Select the chitosan study with its study box.
  await page.check('details.study:has-text("PRJNA628936") summary input[type=checkbox]');
  assert.match(await page.textContent('#selection-summary'), /^4 runs selected from 1 study, 8\.4 GB of FASTQ/);
  await page.click('#btn-to-samples');
  await page.waitForFunction(() => document.querySelectorAll('#sample-table tr').length === 5);
  // treatment and replicate differ between the runs, so they are offered; geo_loc_name is the same everywhere.
  const offered = await page.$$eval('#attr-list label', (ls) => ls.map((l) => l.textContent.trim()));
  assert.ok(offered.includes('treatment') && offered.includes('replicate') && !offered.includes('geo_loc_name'), offered.join(','));
  await page.selectOption('#name-from', 'alias');
  await page.fill('#reads-dir', '/bigdata/reads');
  const sheet = await page.textContent('#sheet-preview');
  assert.equal(sheet.split('\n')[0], 'sample\tfastq1\tfastq2\ttreatment\treplicate');
  assert.equal(sheet.split('\n')[3], 'YB-1\t/bigdata/reads/SRR11625203_1.fastq.gz\t/bigdata/reads/SRR11625203_2.fastq.gz\tchitosan\trep_1');
  assert.equal(await page.$eval('#sheet-check', (e) => e.hidden), true);
  // Edit a cell: the sheet follows.
  await page.fill('#sample-table tr:nth-child(2) input >> nth=0', 'mock');
  assert.match(await page.textContent('#sheet-preview'), /\nYA-1\t\S+\t\S+\tmock\trep_1\n/);
  const [script] = await Promise.all([page.waitForEvent('download'), page.click('#dl-script')]);
  assert.equal(script.suggestedFilename(), 'download.sh');
  const text = readFileSync(await script.path(), 'utf8');
  assert.match(text, /^https:\/\/ftp\.sra\.ebi\.ac\.uk\/vol1\/fastq\/x\/SRR11625203\/SRR11625203_1\.fastq\.gz a{32} SRR11625203_1\.fastq\.gz 1000000000$/m);
  assert.equal(text.match(/\.fastq\.gz [0-9a-f]{32} /g).length, 8);
  assert.deepEqual(errors, []);
});

test('a pasted NCBI search address finds the runs; a run that ENA does not have goes to the SRA tools', async (t) => {
  const { page, errors, asked } = await open(t);
  await page.click('#ncbi-box summary');
  await page.fill('#ncbi-term', 'https://www.ncbi.nlm.nih.gov/sra?term=%22Rhodotorula%20mucilaginosa%22%5Borgn%5D%20AND%20%22biomol%20rna%22%5BProperties%5D&cmd=DetailsSearch');
  await page.click('#btn-search-ncbi');
  await page.waitForSelector('#sra-runs:not([hidden])');
  assert.match(await page.textContent('#search-status'), /^3 runs in 1 studies\. 1 run\(s\) are not in ENA yet/);
  assert.equal(asked[0], 'run_accession="SRR11625203" OR run_accession="SRR11625202" OR run_accession="SRR41232284"');
  await page.click('#btn-select-shown');
  await page.click('#btn-to-samples');
  await page.waitForFunction(() => document.querySelectorAll('#sample-table tr').length === 4);
  assert.match(await page.textContent('#out-summary'), /3 samples, 4 FASTQ files from ENA \(4\.2 GB\), 1 run\(s\) from NCBI with the SRA tools/);
  assert.match(await page.textContent('#sheet-preview'), /\nSRR41232284\tSRR41232284_1\.fastq\.gz\tSRR41232284_2\.fastq\.gz\t/);
  assert.deepEqual(errors, []);
});

test('the draft survives a reload, and Start over clears it', async (t) => {
  const { page } = await open(t);
  await page.fill('#q-taxon', '5537');
  await page.click('#btn-search-ena');
  await page.waitForSelector('#sra-runs:not([hidden])');
  await page.check('details.study:has-text("PRJNA594741") summary input[type=checkbox]');
  await page.reload();
  await page.waitForSelector('body[data-ready="1"]');
  assert.equal(await page.$eval('#sra-runs', (e) => e.hidden), false);
  assert.match(await page.textContent('#selection-summary'), /^1 runs selected/);
  await page.click('#btn-start-over');
  await page.waitForSelector('body[data-ready="1"]');
  assert.equal(await page.$eval('#sra-runs', (e) => e.hidden), true);
});
