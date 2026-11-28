// Public RNA-seq runs (site/sra/): the queries to ENA and NCBI, the parsing of their answers, and what the page writes
// (samples.tsv, a download script, a metadata table). No DOM and no fetch: app.js does the requests, and the unit tests
// load this file in Node.
//
// ENA mirrors the SRA and gives, per run, the FASTQ files with their size and MD5 over HTTPS with a CORS header. NCBI
// E-utilities take the SRA query syntax of the NCBI website, give the run list (RunInfo) and the BioSample attributes
// (treatment, strain, replicate...), also with a CORS header. A run that ENA does not have yet (it copies new SRA runs
// after a delay) is kept: the download script gets it with fasterq-dump (sra-tools).

export const ENA_SEARCH = 'https://www.ebi.ac.uk/ena/portal/api/search';
export const ENA_TAXON_SUGGEST = 'https://www.ebi.ac.uk/ena/taxonomy/rest/suggest-for-search/';
export const EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils';

/** The read_run fields the page asks ENA for. */
export const RUN_FIELDS = [
  'run_accession', 'study_accession', 'secondary_study_accession', 'study_title', 'sample_accession', 'sample_alias',
  'sample_title', 'experiment_title', 'scientific_name', 'tax_id', 'strain', 'library_layout', 'library_strategy',
  'library_source', 'instrument_platform', 'instrument_model', 'read_count', 'base_count', 'fastq_ftp', 'fastq_bytes',
  'fastq_md5', 'first_public',
];

const quote = (s) => `"${String(s).replace(/"/g, '')}"`;

/**
 * The ENA query of the form. `taxon` is a taxonomy id (digits) or a scientific name; with `subtaxa` the query takes the
 * taxon and everything below it (strains, varieties, species of a genus). Empty fields add nothing.
 */
export function enaQuery({ taxon = '', subtaxa = true, rnaOnly = true, platform = '', layout = '', study = '', text = '' } = {}) {
  const parts = [];
  const t = String(taxon).trim();
  if (t) {
    if (/^\d+$/.test(t)) parts.push(subtaxa ? `tax_tree(${t})` : `tax_eq(${t})`);
    else parts.push(`scientific_name=${quote(t)}`);
  }
  if (rnaOnly) parts.push('library_source="TRANSCRIPTOMIC"');
  if (platform) parts.push(`instrument_platform=${quote(platform)}`);
  if (layout) parts.push(`library_layout=${quote(layout)}`);
  const studies = String(study).split(/[\s,;]+/).filter(Boolean);
  if (studies.length) {
    parts.push('(' + studies.map((s) => /^(SRP|ERP|DRP)\d+$/i.test(s)
      ? `secondary_study_accession=${quote(s.toUpperCase())}` : `study_accession=${quote(s.toUpperCase())}`).join(' OR ') + ')');
  }
  const words = String(text).trim();
  if (words) {
    const w = `"*${words.replace(/"/g, '')}*"`;
    parts.push(`(study_title=${w} OR sample_title=${w} OR experiment_title=${w})`);
  }
  return parts.join(' AND ');
}

/** The ENA query that takes these runs (a few hundred per request; the page sends it as a POST). */
export const enaRunsQuery = (runs) => runs.map((r) => `run_accession=${quote(r)}`).join(' OR ');

/** The form body of an ENA read_run search. */
export function enaSearchBody(query, { limit = 0 } = {}) {
  return new URLSearchParams({ result: 'read_run', query, fields: RUN_FIELDS.join(','), format: 'tsv', limit: String(limit) });
}

/**
 * The NCBI SRA query in what the user pasted: a search URL of the NCBI website (its `term` parameter) or the query
 * itself. A bare accession (PRJNA…, SRP…, GSE…, SRR…) is a query too.
 */
export function ncbiTerm(input) {
  const s = String(input).trim();
  if (/^https?:\/\//i.test(s)) {
    try {
      const url = new URL(s);
      const term = url.searchParams.get('term');
      if (term) return term.trim();
      const acc = url.searchParams.get('acc') || url.searchParams.get('study');
      if (acc) return acc.trim();
    } catch { /* not a URL after all */ }
  }
  return s;
}

/** TSV text with a header line into objects. */
export function parseTsv(text) {
  const lines = String(text).split(/\r?\n/).filter((l) => l.length);
  if (!lines.length) return [];
  const head = lines[0].split('\t');
  return lines.slice(1).map((l) => {
    const v = l.split('\t');
    return Object.fromEntries(head.map((h, i) => [h, v[i] ?? '']));
  });
}

/** CSV text (RFC 4180: quoted fields with commas, "" for a quote) into objects. NCBI RunInfo repeats its header. */
export function parseCsv(text) {
  const rows = [];
  let field = '', row = [], quoted = false;
  const s = String(text);
  for (let i = 0; i < s.length; i++) {
    const c = s[i];
    if (quoted) {
      if (c === '"' && s[i + 1] === '"') { field += '"'; i++; } else if (c === '"') quoted = false; else field += c;
    } else if (c === '"') quoted = true;
    else if (c === ',') { row.push(field); field = ''; }
    else if (c === '\n' || c === '\r') {
      if (c === '\r' && s[i + 1] === '\n') i++;
      row.push(field); field = '';
      if (row.some((x) => x !== '')) rows.push(row);
      row = [];
    } else field += c;
  }
  if (field !== '' || row.length) { row.push(field); if (row.some((x) => x !== '')) rows.push(row); }
  if (!rows.length) return [];
  const head = rows[0];
  return rows.slice(1).filter((r) => r.join(',') !== head.join(',')).map((r) => Object.fromEntries(head.map((h, i) => [h, r[i] ?? ''])));
}

/** The columns of NCBI RunInfo CSV, in order. E-utilities now sends it without this header line. */
export const RUNINFO_COLUMNS = ['Run', 'ReleaseDate', 'LoadDate', 'spots', 'bases', 'spots_with_mates', 'avgLength', 'size_MB',
  'AssemblyName', 'download_path', 'Experiment', 'LibraryName', 'LibraryStrategy', 'LibrarySelection', 'LibrarySource',
  'LibraryLayout', 'InsertSize', 'InsertDev', 'Platform', 'Model', 'SRAStudy', 'BioProject', 'Study_Pubmed_id', 'ProjectID',
  'Sample', 'BioSample', 'SampleType', 'TaxID', 'ScientificName', 'SampleName', 'g1k_pop_code', 'source', 'g1k_analysis_group',
  'Subject_ID', 'Sex', 'Disease', 'Tumor', 'Affection_Status', 'Analyte_Type', 'Histological_Type', 'Body_Site', 'CenterName',
  'Submission', 'dbgap_study_accession', 'Consent', 'RunHash', 'ReadHash'];

/** NCBI RunInfo CSV with or without its header line: rows whose first field is a run accession. */
export function parseRunInfo(text) {
  const t = String(text);
  const withHead = /^\s*Run,/.test(t) ? t : `${RUNINFO_COLUMNS.join(',')}\n${t}`;
  return parseCsv(withHead).filter((r) => /^[SED]RR\d+$/.test(r.Run || ''));
}

/** A run from an ENA read_run row. `files`: the FASTQ files (https URL, bytes, MD5, name); none when ENA has none. */
export function runFromEna(r) {
  const urls = (r.fastq_ftp || '').split(';').filter(Boolean);
  const bytes = (r.fastq_bytes || '').split(';');
  const md5 = (r.fastq_md5 || '').split(';');
  const files = urls.map((u, i) => ({
    url: u.startsWith('http') ? u : `https://${u.replace(/^ftp:\/\//, '')}`,
    name: u.split('/').pop(),
    bytes: Number(bytes[i]) || 0,
    md5: md5[i] || '',
  }));
  return {
    run: r.run_accession,
    study: r.study_accession,
    srp: r.secondary_study_accession || '',
    studyTitle: r.study_title || '',
    sample: r.sample_accession,
    sampleAlias: r.sample_alias || '',
    sampleTitle: r.sample_title || '',
    experimentTitle: r.experiment_title || '',
    organism: r.scientific_name || '',
    strain: r.strain || '',
    layout: r.library_layout || '',
    strategy: r.library_strategy || '',
    platform: r.instrument_platform || '',
    instrument: r.instrument_model || '',
    reads: Number(r.read_count) || 0,
    bases: Number(r.base_count) || 0,
    released: r.first_public || '',
    files,
    inEna: true,
  };
}

/** A run from an NCBI RunInfo row (when ENA does not have it yet): no FASTQ URLs, fasterq-dump gets it. */
export function runFromRunInfo(r) {
  return {
    run: r.Run, study: r.BioProject || '', srp: r.SRAStudy || '', studyTitle: '', sample: r.BioSample || '',
    sampleAlias: r.SampleName || '', sampleTitle: '', experimentTitle: '', organism: r.ScientificName || '', strain: '',
    layout: r.LibraryLayout || '', strategy: r.LibraryStrategy || '', platform: r.Platform || '', instrument: r.Model || '',
    reads: Number(r.spots) || 0, bases: Number(r.bases) || 0, released: (r.ReleaseDate || '').slice(0, 10), files: [], inEna: false,
  };
}

/** Mate 1 and mate 2 of a run (ENA lists `_1`, `_2`, and for some runs also an unpaired file without a suffix). */
export function mates(run) {
  const f1 = run.files.find((f) => /_1\.f(ast)?q\.gz$/.test(f.name));
  const f2 = run.files.find((f) => /_2\.f(ast)?q\.gz$/.test(f.name));
  if (f1 && f2) return { fastq1: f1, fastq2: f2 };
  const single = run.files.find((f) => !/_[12]\.f(ast)?q\.gz$/.test(f.name)) || run.files[0];
  return single ? { fastq1: single, fastq2: null } : { fastq1: null, fastq2: null };
}

/** The local file names of a run (as the download script writes them). */
export function localNames(run) {
  const m = mates(run);
  if (m.fastq1) return { fastq1: m.fastq1.name, fastq2: m.fastq2?.name || '' };
  // fasterq-dump --split-3 names
  return run.layout === 'PAIRED' ? { fastq1: `${run.run}_1.fastq.gz`, fastq2: `${run.run}_2.fastq.gz` } : { fastq1: `${run.run}.fastq.gz`, fastq2: '' };
}

/** The BioSample attributes in an NCBI efetch biosample XML: {SAMN…: {attribute: value}}. */
export function biosampleAttributes(xml) {
  const out = {};
  const blocks = String(xml).split(/<BioSample\b/).slice(1);
  for (const b of blocks) {
    const acc = (b.match(/\baccession="([^"]+)"/) || [])[1];
    if (!acc) continue;
    const attrs = {};
    for (const m of b.matchAll(/<Attribute\b([^>]*)>([^<]*)<\/Attribute>/g)) {
      const name = (m[1].match(/harmonized_name="([^"]+)"/) || m[1].match(/attribute_name="([^"]+)"/) || [])[1];
      const value = unescapeXml(m[2]).trim();
      if (name && value && !/^(not applicable|missing|not collected|n\/?a|none|unknown)$/i.test(value)) attrs[name] = value;
    }
    const title = (b.match(/<Title>([^<]*)<\/Title>/) || [])[1];
    if (title) attrs.title ??= unescapeXml(title).trim();
    out[acc] = attrs;
  }
  return out;
}
const unescapeXml = (s) => s.replace(/&lt;/g, '<').replace(/&gt;/g, '>').replace(/&quot;/g, '"').replace(/&apos;/g, "'").replace(/&amp;/g, '&');

/**
 * The attribute names worth a column: present in at least two runs and not the same in all of them (a column that
 * separates samples). Sorted by how many runs have them.
 */
export function usefulAttributes(runs, attrsBySample) {
  const seen = new Map();
  for (const r of runs) for (const [k, v] of Object.entries(attrsBySample[r.sample] || {})) {
    if (!seen.has(k)) seen.set(k, new Map());
    seen.get(k).set(r.run, v);
  }
  return [...seen.entries()]
    .filter(([, byRun]) => byRun.size >= 2 && new Set(byRun.values()).size > 1)
    .sort((a, b) => b[1].size - a[1].size || a[0].localeCompare(b[0]))
    .map(([k]) => k);
}

/** A sample name safe for the sheet: letters, digits, `_`, `.`, `-`. */
export const safeName = (s) => String(s).trim().replace(/[^A-Za-z0-9_.-]+/g, '_').replace(/^_+|_+$/g, '') || 'sample';

/** A covariate value the command-line sheet parser accepts (no spaces or other punctuation); empty stays empty. */
export const safeValue = (s) => (String(s ?? '').trim() ? safeName(s) : '');

/** Sample names for the runs: the run accession, the sample alias, or the sample title; made unique with _2, _3. */
export function sampleNames(runs, how = 'run') {
  const used = new Map();
  return runs.map((r) => {
    const base = safeName(how === 'alias' ? (r.sampleAlias || r.run) : how === 'title' ? (r.sampleTitle || r.sampleAlias || r.run) : r.run);
    const n = (used.get(base) || 0) + 1;
    used.set(base, n);
    return n === 1 ? base : `${base}_${n}`;
  });
}

const tsvCell = (x) => String(x ?? '').replace(/[\t\r\n]+/g, ' ').trim();

/**
 * samples.tsv of the command-line tool and the Analyze page: sample, fastq1, fastq2, then the covariate columns (values
 * made safe for the sheet parser: `biological replicate 1` becomes `biological_replicate_1`).
 * `columns`: [{name, values: {run: value}}]. `prefix`: the folder of the reads ('' for bare file names).
 */
export function samplesTsv(runs, names, columns = [], prefix = '') {
  const p = prefix && !prefix.endsWith('/') ? `${prefix}/` : prefix;
  const head = ['sample', 'fastq1', 'fastq2', ...columns.map((c) => safeName(c.name))];
  const lines = runs.map((r, i) => {
    const f = localNames(r);
    return [names[i], p + f.fastq1, f.fastq2 ? p + f.fastq2 : '', ...columns.map((c) => safeValue(c.values[r.run]))].map(tsvCell).join('\t');
  });
  return [head.join('\t'), ...lines].join('\n') + '\n';
}

/** Every field the page has for the runs (and the BioSample attributes), for the records. */
export function metadataTsv(runs, attrsBySample = {}) {
  const keys = [...new Set(runs.flatMap((r) => Object.keys(attrsBySample[r.sample] || {})))].sort();
  const fixed = ['run', 'study', 'srp', 'studyTitle', 'sample', 'sampleAlias', 'sampleTitle', 'experimentTitle', 'organism', 'strain',
    'layout', 'strategy', 'platform', 'instrument', 'reads', 'bases', 'released'];
  const head = [...fixed, ...keys.map((k) => `biosample_${safeName(k)}`), 'fastq_urls', 'fastq_md5'];
  const lines = runs.map((r) => [...fixed.map((k) => r[k]), ...keys.map((k) => (attrsBySample[r.sample] || {})[k]),
    r.files.map((f) => f.url).join(';'), r.files.map((f) => f.md5).join(';')].map(tsvCell).join('\t'));
  return [head.join('\t'), ...lines].join('\n') + '\n';
}

/**
 * A bash script that gets the runs into the folder it is run from (or $1), choosing the fastest tool it finds:
 *   - ENA FASTQ files with aria2c (several connections per file, several files at a time) when it is installed, else curl;
 *     every file is checked against its ENA MD5, partial files are resumed, and finished files are skipped on a re-run;
 *   - runs that ENA does not have yet (or every run, with METHOD=sra) from NCBI with parallel-fastq-dump, else
 *     fasterq-dump (compressed with pigz when installed), else fastq-dump. These files have no published MD5.
 * Settings are environment variables (METHOD, SRA_TOOL, JOBS, CONN, THREADS), listed at the top of the script.
 */
export function downloadScript(runs, { title = 'qRNAmap public reads' } = {}) {
  const enaRuns = runs.filter((r) => r.files.length);
  const files = enaRuns.flatMap((r) => [mates(r).fastq1, mates(r).fastq2].filter(Boolean));
  const sraOnly = runs.filter((r) => !r.files.length);
  const total = files.reduce((n, f) => n + f.bytes, 0);
  const layout = (r) => (r.layout === 'PAIRED' && (r.files.length === 0 || mates(r).fastq2) ? 'PAIRED' : 'SINGLE');
  return `#!/usr/bin/env bash
# ${title}
# ${runs.length} runs: ${files.length} FASTQ files from ENA (${(total / 1e9).toFixed(1)} GB)${sraOnly.length ? `, ${sraOnly.length} run(s) not in ENA yet (from NCBI with the SRA tools)` : ''}.
# Made by the qRNAmap public-data page on ${new Date().toISOString().slice(0, 10)}.
#
# Usage: bash download.sh [folder]            Run it again after an interruption: finished files are skipped,
#                                             partial files are resumed.
# Settings (environment variables), for example  JOBS=6 CONN=8 bash download.sh reads/
#   METHOD=auto      ENA files with aria2c when installed (fastest), else curl; runs not in ENA with the SRA tools
#   METHOD=aria2c    ENA files with aria2c          METHOD=curl   ENA files with curl
#   METHOD=sra       every run from NCBI with the SRA tools instead of the ENA files (no MD5 check possible)
#   SRA_TOOL=auto    parallel-fastq-dump, else fasterq-dump, else fastq-dump; or name one of them
#   JOBS=4           files (ENA) or runs (SRA tools) at a time
#   CONN=4           aria2c connections per file
#   THREADS=4        threads of parallel-fastq-dump, fasterq-dump and pigz
# Tools: conda install -c conda-forge -c bioconda aria2 sra-tools parallel-fastq-dump pigz   (brew install aria2 on macOS)
set -euo pipefail
DIR="\${1:-.}"; mkdir -p "$DIR"; cd "$DIR"
METHOD="\${METHOD:-auto}"; SRA_TOOL="\${SRA_TOOL:-auto}"; JOBS="\${JOBS:-4}"; CONN="\${CONN:-4}"; THREADS="\${THREADS:-4}"
export SRA_TOOL THREADS
have() { command -v "$1" >/dev/null 2>&1; }
md5() { if have md5sum; then md5sum "$1" | cut -d" " -f1; else md5 -q "$1"; fi; }
export -f have md5

# run, layout, in ENA (1/0)
RUNS=$(cat <<'EOF'
${runs.map((r) => `${r.run} ${layout(r)} ${r.files.length ? 1 : 0}`).join('\n')}
EOF
)
# ENA files: url, MD5, name, bytes
FILES=$(cat <<'EOF'
${files.map((f) => `${f.url} ${f.md5} ${f.name} ${f.bytes || 0}`).join('\n')}
EOF
)

ena_curl() {  # url md5 name [bytes]
  local url="$1" sum="$2" name="$3"
  if [ -s "$name" ] && [ "$(md5 "$name")" = "$sum" ]; then echo "ok   $name (already here)"; return 0; fi
  curl -fsSL --retry 8 --retry-delay 5 -C - -o "$name.part" "$url" || { rm -f "$name.part"; curl -fsSL --retry 8 --retry-delay 5 -o "$name.part" "$url"; } || { echo "FAIL $name: download" >&2; return 1; }
  if [ "$(md5 "$name.part")" != "$sum" ]; then echo "FAIL $name: MD5 does not match (removed; run the script again)" >&2; rm -f "$name.part"; return 1; fi
  mv "$name.part" "$name"; echo "ok   $name"
}
export -f ena_curl

ena_aria2c() {  # all ENA files: aria2c checks each MD5 itself
  local list; list=$(mktemp); local names=()
  local sizes=()  # bash 3.2 (macOS) has no associative arrays
  while read -r url sum name size; do
    [ -n "$url" ] || continue
    if [ -s "$name" ] && [ ! -e "$name.aria2" ] && [ "$(md5 "$name")" = "$sum" ]; then echo "ok   $name (already here)"; continue; fi
    printf '%s\\n  out=%s\\n  checksum=md5=%s\\n' "$url" "$name" "$sum" >> "$list"; names+=("$name"); sizes+=("\${size:-0}")
  done <<< "$FILES"
  local status=0
  if [ -s "$list" ]; then
    aria2c -i "$list" -j "$JOBS" -x "$CONN" -s "$CONN" -k 1M -c --auto-file-renaming=false --allow-overwrite=true \\
      --max-tries=10 --retry-wait=5 --console-log-level=warn --summary-interval=60 --download-result=hide || status=1
    local i name
    for i in "\${!names[@]}"; do
      name="\${names[$i]}"
      if [ -s "$name" ] && [ ! -e "$name.aria2" ]; then echo "ok   $name"; continue; fi
      status=1
      # Full size but not finished: the MD5 did not match. Remove it, so the next run starts again (a short file is resumed).
      if [ -e "$name" ] && [ "\${sizes[$i]}" -gt 0 ] && [ "$(wc -c < "$name" | tr -d ' ')" -ge "\${sizes[$i]}" ]; then
        rm -f "$name" "$name.aria2"; echo "FAIL $name: MD5 does not match (removed; run the script again)" >&2
      else echo "FAIL $name: download incomplete (run the script again to resume)" >&2; fi
    done
  fi
  rm -f "$list"; return $status
}

sra_dump() {  # run layout: FASTQ from NCBI with parallel-fastq-dump, fasterq-dump or fastq-dump
  local run="$1" layout="$2" tool="$SRA_TOOL" want
  if [ "$layout" = PAIRED ]; then want="\${run}_1.fastq.gz"; else want="\${run}.fastq.gz"; fi
  if [ -s "$want" ]; then echo "ok   $run (already here)"; return 0; fi
  if [ "$tool" = auto ]; then for t in parallel-fastq-dump fasterq-dump fastq-dump; do if have "$t"; then tool="$t"; break; fi; done; fi
  if [ "$tool" = auto ] || ! have "$tool"; then echo "FAIL $run: no SRA tool (conda install -c bioconda sra-tools parallel-fastq-dump)" >&2; return 1; fi
  local tmp="$run.tmp"; rm -rf "$tmp"; mkdir -p "$tmp"
  case "$tool" in
    parallel-fastq-dump) parallel-fastq-dump --sra-id "$run" --threads "$THREADS" --split-files --gzip --outdir "$tmp" --tmpdir "$tmp" >/dev/null 2>>"$tmp/log" ;;
    fasterq-dump) fasterq-dump --split-3 --threads "$THREADS" --outdir "$tmp" --temp "$tmp" "$run" >/dev/null 2>>"$tmp/log" &&
      { if have pigz; then pigz -p "$THREADS" "$tmp"/*.fastq; else gzip "$tmp"/*.fastq; fi; } ;;
    fastq-dump) fastq-dump --split-3 --gzip --outdir "$tmp" "$run" >/dev/null 2>>"$tmp/log" ;;
    *) echo "FAIL $run: unknown SRA_TOOL $tool" >&2; rm -rf "$tmp"; return 1 ;;
  esac || { echo "FAIL $run: $tool failed: $(tail -n 3 "$tmp/log" 2>/dev/null | tr '\\n' ' ')" >&2; rm -rf "$tmp"; return 1; }
  # Names as in samples.tsv: run_1/run_2 for a pair, run.fastq.gz for single-end (--split-files names it run_1).
  if [ "$layout" = PAIRED ]; then
    if [ ! -s "$tmp/\${run}_1.fastq.gz" ] || [ ! -s "$tmp/\${run}_2.fastq.gz" ]; then echo "FAIL $run: $tool gave no mate files" >&2; rm -rf "$tmp"; return 1; fi
    mv "$tmp/\${run}_2.fastq.gz" . && mv "$tmp/\${run}_1.fastq.gz" .
  else
    local f="$tmp/\${run}.fastq.gz"; [ -s "$f" ] || f="$tmp/\${run}_1.fastq.gz"
    if [ ! -s "$f" ]; then echo "FAIL $run: $tool gave no FASTQ" >&2; rm -rf "$tmp"; return 1; fi
    mv "$f" "\${run}.fastq.gz"
  fi
  rm -rf "$tmp"; echo "ok   $run ($tool)"
}
export -f sra_dump

status=0
case "$METHOD" in
  sra) sra_runs=$(awk 'NF{print $1, $2}' <<< "$RUNS") ;;
  auto|aria2c|curl)
    sra_runs=$(awk 'NF && $3 == 0 {print $1, $2}' <<< "$RUNS")
    tool="$METHOD"; if [ "$tool" = auto ]; then if have aria2c; then tool=aria2c; else tool=curl; fi; fi
    if [ "$tool" = aria2c ] && ! have aria2c; then echo "aria2c not found (conda install -c conda-forge aria2, or brew install aria2)" >&2; exit 1; fi
    if [ -n "$(awk NF <<< "$FILES")" ]; then
      echo "ENA files with $tool ($JOBS at a time$([ "$tool" = aria2c ] && echo ", $CONN connections each"))"
      if [ "$tool" = aria2c ]; then ena_aria2c || status=1
      else awk NF <<< "$FILES" | xargs -P "$JOBS" -n 4 bash -c 'ena_curl "$0" "$1" "$2"' || status=1; fi
    fi ;;
  *) echo "METHOD must be auto, aria2c, curl or sra" >&2; exit 1 ;;
esac
if [ -n "$sra_runs" ]; then
  echo "Runs from NCBI with the SRA tools ($JOBS at a time)"
  xargs -P "$JOBS" -n 2 bash -c 'sra_dump "$0" "$1"' <<< "$sra_runs" || status=1
fi
if [ "$status" -eq 0 ]; then echo "All files are in $PWD"; else echo "Some files failed (see FAIL above); run the script again to retry them." >&2; fi
exit $status
`;
}

/** Runs grouped by study (BioProject), in the order of first appearance. */
export function byStudy(runs) {
  const groups = new Map();
  for (const r of runs) {
    if (!groups.has(r.study)) groups.set(r.study, { study: r.study, srp: r.srp, title: r.studyTitle, runs: [] });
    const g = groups.get(r.study);
    g.runs.push(r);
    if (!g.title && r.studyTitle) g.title = r.studyTitle;
  }
  return [...groups.values()];
}

/** Bytes as "1.2 GB". */
export function size(bytes) {
  if (!bytes) return '';
  const u = ['B', 'kB', 'MB', 'GB', 'TB'];
  let i = 0, x = bytes;
  while (x >= 1000 && i < u.length - 1) { x /= 1000; i++; }
  return `${x.toFixed(x < 10 && i > 0 ? 1 : 0)} ${u[i]}`;
}
