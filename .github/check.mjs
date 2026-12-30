import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { closeSync, openSync, readFileSync, unlinkSync } from 'node:fs';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { inflateSync } from 'node:zlib';

process.chdir(fileURLToPath(new URL('../', import.meta.url)));
const read = path => readFileSync(path, 'latin1');
const bases = ['paper/main', 'paper/tlms-submission'];
const windows = process.platform === 'win32';
const env = { ...process.env, PYTHONUNBUFFERED: '1', SOURCE_DATE_EPOCH: '1798588800' };
if (windows) env.FONTCONFIG_FILE = join(process.cwd(), '.github/fonts.conf');

// File descriptors work even when the Windows runner denies child pipes.
function run(command, args, log, binary = false) {
  const path = log ?? 'paper/check-' + process.pid + '.log';
  const fd = openSync(path, log ? 'w' : 'wx');
  try {
    let result;
    try {
      result = spawnSync(command, args, { env, stdio: ['ignore', fd, binary ? 'inherit' : fd] });
    } finally {
      closeSync(fd);
    }
    if (result.error) throw result.error;
    const output = readFileSync(path, binary ? 'latin1' : 'utf8');
    assert.equal(result.status, 0, command + ' failed\n' + (binary ? '' : output));
    return output;
  } finally {
    if (!log) unlinkSync(path);
  }
}

const git = (...args) => run('git', ['-c', 'safe.directory=' + process.cwd().replaceAll('\\', '/'),
  ...args], undefined, true);
const files = git('ls-files', '-z', '--cached', '--others', '--exclude-standard').split('\0');
const ascii = (s, path) => assert.doesNotMatch(s, /[^\t\n\r\x20-\x7e]/, path);
for (const path of files) {
  if (/\.(tex|md|py|mjs|ya?ml|json|cff|conf)$|(^|\/)(LICENSE|\.gitignore|\.gitattributes)$/i.test(path))
    ascii(read(Buffer.from(path, 'latin1')), path);
}

const sources = bases.map(base => read(base + '.tex'));
assert(sources[0] === sources[1], 'TeX sources differ');
for (const src of sources) {
  assert.deepEqual(src.match(/^% (?:BEGIN|END)_DISCLOSURE\r?$/gm)?.map(s => s.trim()),
    ['% BEGIN_DISCLOSURE', '% END_DISCLOSURE']);
  const block = /^% BEGIN_DISCLOSURE\r?\n([\s\S]+?)^% END_DISCLOSURE\r?$/m.exec(src);
  assert(block && block[1].includes('omoriray') && block[1].includes('AI assistance'));
  assert.doesNotMatch(src, /check\.mjs|\.github/);
  const tex = src.replace(/(?<!\\)%.*/g, '');
  const keys = pattern => [...tex.matchAll(pattern)].map(m => m[1]);
  const labels = keys(/\\label\{([^}]+)\}/g);
  const bibliography = keys(/\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}/g);
  assert.equal(new Set(labels).size, labels.length, 'Duplicate label');
  assert.equal(new Set(bibliography).size, bibliography.length, 'Duplicate citation key');
  for (const label of keys(/\\(?:eqref|ref|pageref)\*?\{([^}]+)\}/g))
    assert(labels.includes(label), 'Undefined reference ' + label);
  for (const group of keys(/\\cite(?:\[[^\]]*\])?\{([^}]+)\}/g))
    for (const key of group.split(',')) assert(bibliography.includes(key.trim()), 'Undefined citation ' + key);
}
const meta = JSON.parse(read('.zenodo.json'));
assert.deepEqual(meta.creators, [{ name: 'omoriray' }]);
assert(meta.description.includes('OpenAI Codex') && read('README.md').startsWith('# ' + meta.title));
assert.deepEqual([...read('CITATION.cff').matchAll(/family-names: (.+)/g)].map(m => m[1]),
  ['omoriray', 'omoriray']);
console.log('ASCII, metadata and edition sync passed.');

const python = windows ? 'python' : 'python3';
const summary = run(python, ['-B', 'scripts/verify_certificates.py']);
process.stdout.write(summary);
const [, checks, mutations] = /PASS: (\d+) assertions, (\d+) mutations caught/.exec(summary);
assert.equal(summary.match(/^\w+: \d+ assertions$/gm)?.length, 10);
assert.equal(checks, '14964');
assert.equal(mutations, '28');
for (const path of [...bases.map(b => b + '.tex'), 'README.md'])
  assert(/\bten suites pass 14964 assertions and detect all 28 mutations\b/i.test(read(path).replace(/\s+/g, ' ')),
    'Stale software verification counts in ' + path);
// Release metadata records the verification run for v2.0.0.
for (const path of ['.zenodo.json', 'CITATION.cff', 'README.md'])
  assert(read(path).replace(/\s+/g, ' ').includes('Nine suites pass 14826 assertions and detect all 22 mutations'),
    'Missing v2.0.0 verification record in ' + path);

const version = run('tectonic', ['--version']).trim();
console.log(version);
assert.equal(version, 'Tectonic 0.17.0');
const counts = bases.map(base => {
  const output = run('tectonic', ['-X', 'compile', '--keep-logs', base + '.tex'], base + '.build.log');
  const log = read(base + '.log');
  const bad = (output + '\n' + log).split(/\r?\n/).filter(line =>
    /^!|\b(?:warning|error)s?:|(?:LaTeX|Package \S+|Font|Class \S+) (?:Warning|Error)|overfull|underfull|missing character|undefined (?:references?|citations?)|(?:citation|reference).*undefined|multiply defined|duplicate destination|fontconfig error/i.test(line));
  assert.equal(bad.length, 0, bad.join('\n'));
  return Number(/Output written on .+?\((\d+) pages?[,)]/.exec(log)[1]);
});
assert.equal(counts[0], counts[1]);
process.stdout.write(run(process.execPath, ['scripts/ascii-pdf.mjs']));

function pages(pdf, path) {
  ascii(pdf, path);
  assert(pdf.startsWith('%PDF-1.5\n%ASCII\n'));
  const offset = Number(/startxref\n(\d+)\n%%EOF\n$/.exec(pdf)[1]);
  assert(/^\d+ 0 obj\n<<\/Type\/XRef/.test(pdf.slice(offset)), 'Invalid xref in ' + path);
  const streams = [...pdf.matchAll(/\nstream\n([\da-f\n]+)>\nendstream/g)]
    .map(m => inflateSync(Buffer.from(m[1].replaceAll('\n', ''), 'hex')).toString('latin1'));
  assert.equal(streams.length, pdf.split('\nstream\n').length - 1);
  const hex = value => Buffer.from('\ufeff' + value, 'utf16le').swap16().toString('hex');
  assert(streams.some(s => s.includes('/Title<' + hex(meta.title) + '>/Author<' + hex('omoriray') + '>')),
    'PDF metadata mismatch in ' + path);
  return streams.filter(s => s.includes(' BT '));
}

let committed = [];
if (process.argv.includes('--compare-head')) {
  if (git('rev-parse', '--revs-only', 'HEAD').trim())
    committed = git('ls-tree', '--name-only', '-r', 'HEAD', '--', ...bases.map(b => b + '.pdf')).trim().split(/\r?\n/).filter(Boolean);
  if (!committed.length) console.log('No PDFs in HEAD; comparison skipped.');
}
const rebuilt = bases.map((base, i) => {
  const path = base + '.pdf';
  const current = pages(read(path), path);
  assert.equal(current.length, counts[i]);
  if (committed.includes(path)) {
    const previous = pages(git('cat-file', 'blob', 'HEAD:' + path), path);
    assert(current.length === previous.length && current.every((s, j) => s === previous[j]),
      'Stale PDF in HEAD: ' + path);
  }
  console.log(path + ': ' + counts[i] + ' pages, errors=0 warnings=0 overfull=0 underfull=0 undefined=0');
  return current;
});
assert(rebuilt[0].every((s, j) => s === rebuilt[1][j]), 'PDF page content differs');
console.log('ASCII PDFs and decoded page equality passed.');
process.stdout.write(run(python, ['-B', '-c', `
from importlib.util import find_spec
if find_spec("pymupdf") is None:
    print("Pixel comparison skipped (PyMuPDF unavailable).")
else:
    import pymupdf
    with pymupdf.open("paper/main.pdf") as a, pymupdf.open("paper/tlms-submission.pdf") as b:
        if len(a) != len(b) or len(a) != ${counts[0]}:
            raise AssertionError("Rendered PDF page count mismatch")
        for i, (left, right) in enumerate(zip(a, b), 1):
            x, y = (p.get_pixmap(dpi=144, colorspace=pymupdf.csRGB) for p in (left, right))
            if x.irect != y.irect or x.samples != y.samples:
                raise AssertionError(f"Rendered pixels differ on page {i}")
        print(f"Pixel equality passed for {len(a)} pages at 144 dpi (RGB).")
`]));
console.log('All checks passed.');
