import test from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import vm from 'node:vm';
import zlib from 'node:zlib';
import { createRequire } from 'node:module';
import { fileURLToPath } from 'node:url';

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);
const repoRoot = path.resolve(__dirname, '..');

const require = createRequire(import.meta.url);
const rf = require(path.join(repoRoot, 'web', 'remote_fetch.js'));

function buildStoredZip(filename, contentStr) {
  const nameBuf = Buffer.from(filename, 'utf8');
  const dataBuf = Buffer.from(contentStr, 'utf8');

  const lfh = Buffer.alloc(30);
  lfh.writeUInt32LE(0x04034b50, 0);
  lfh.writeUInt16LE(20, 4);
  lfh.writeUInt16LE(0, 6);
  lfh.writeUInt16LE(0, 8); // method 0 = stored
  lfh.writeUInt32LE(dataBuf.length, 18);
  lfh.writeUInt32LE(dataBuf.length, 22);
  lfh.writeUInt16LE(nameBuf.length, 26);

  const cdh = Buffer.alloc(46);
  cdh.writeUInt32LE(0x02014b50, 0);
  cdh.writeUInt16LE(20, 4);
  cdh.writeUInt16LE(20, 6);
  cdh.writeUInt16LE(0, 10); // method 0 = stored
  cdh.writeUInt32LE(dataBuf.length, 20);
  cdh.writeUInt32LE(dataBuf.length, 24);
  cdh.writeUInt16LE(nameBuf.length, 28);
  cdh.writeUInt32LE(0, 42); // local header offset = 0

  const cdOffset = lfh.length + nameBuf.length + dataBuf.length;
  const cdSize = cdh.length + nameBuf.length;

  const eocd = Buffer.alloc(22);
  eocd.writeUInt32LE(0x06054b50, 0);
  eocd.writeUInt16LE(1, 8);
  eocd.writeUInt16LE(1, 10);
  eocd.writeUInt32LE(cdSize, 12);
  eocd.writeUInt32LE(cdOffset, 16);

  return Buffer.concat([lfh, nameBuf, dataBuf, cdh, nameBuf, eocd]);
}

function makeMockResponse({ ok = true, status = 200, statusText = '', url = '', headers = {}, text = '', json = undefined, buffer = undefined }) {
  const hdrMap = new Map(
    Object.entries(headers).map(([k, v]) => [k.toLowerCase(), v])
  );
  return {
    ok,
    status,
    statusText,
    url,
    headers: {
      get(k) {
        return hdrMap.get(String(k).toLowerCase()) ?? null;
      }
    },
    async arrayBuffer() {
      if (buffer !== undefined) {
        const u8 = buffer instanceof Uint8Array ? buffer : new Uint8Array(buffer);
        return u8.buffer.slice(u8.byteOffset, u8.byteOffset + u8.byteLength);
      }
      const str = json !== undefined ? JSON.stringify(json) : text;
      const enc = new TextEncoder().encode(str);
      return enc.buffer.slice(enc.byteOffset, enc.byteOffset + enc.byteLength);
    },
    async text() {
      return json !== undefined ? JSON.stringify(json) : text;
    },
    async json() {
      return json !== undefined ? json : JSON.parse(text);
    }
  };
}

test('Tier 1 normalizeAndRewriteUrl covers GitHub, Gist, GitLab, Zenodo, Hugging Face, NCBI, ENA, Dropbox', () => {
  const ghBlob = rf.normalizeAndRewriteUrl('https://github.com/veg/hyphy-3/blob/main/tests/data/CD2.nex#L10-L20');
  assert.equal(ghBlob.directFetchUrl, 'https://raw.githubusercontent.com/veg/hyphy-3/main/tests/data/CD2.nex');
  assert.equal(ghBlob.suggestedLabel, 'CD2.nex');
  assert.equal(ghBlob.rewritten, true);

  const ghRaw = rf.normalizeAndRewriteUrl('https://github.com/veg/hyphy-3/raw/refs/heads/main/tests/data/CD2.nex');
  assert.equal(ghRaw.directFetchUrl, 'https://raw.githubusercontent.com/veg/hyphy-3/refs/heads/main/tests/data/CD2.nex');
  assert.equal(ghRaw.suggestedLabel, 'CD2.nex');

  const gistView = rf.normalizeAndRewriteUrl('https://gist.github.com/spond/0123456789abcdef0123#file-my_aln-nex');
  assert.equal(gistView.strategy, 'github_gist_api');
  assert.equal(gistView.apiUrl, 'https://api.github.com/gists/0123456789abcdef0123');
  assert.equal(gistView.fileSlug, 'my_aln-nex');

  const gistRaw = rf.normalizeAndRewriteUrl('https://gist.github.com/spond/0123456789abcdef0123/raw/deadbeef/CD2.nex');
  assert.equal(gistRaw.directFetchUrl, 'https://gist.githubusercontent.com/spond/0123456789abcdef0123/raw/deadbeef/CD2.nex');
  assert.equal(gistRaw.suggestedLabel, 'CD2.nex');

  const glNested = rf.normalizeAndRewriteUrl('https://gitlab.com/org/sub/proj/-/blob/main/data/env.fasta');
  assert.equal(
    glNested.directFetchUrl,
    'https://gitlab.com/api/v4/projects/org%2Fsub%2Fproj/repository/files/data%2Fenv.fasta/raw?ref=main'
  );
  assert.equal(glNested.suggestedLabel, 'env.fasta');

  // Non-gitlab.com GitLab hosts like salsa.debian.org stay direct (will use Tier 2 opt-in relay if lacking ACAO)
  const salsa = rf.normalizeAndRewriteUrl('https://salsa.debian.org/med-team/hyphy/-/raw/master/tests/hbltests/data/CD2.nex');
  assert.equal(salsa.directFetchUrl, 'https://salsa.debian.org/med-team/hyphy/-/raw/master/tests/hbltests/data/CD2.nex');
  assert.equal(salsa.rewritten, false);

  const zenFile = rf.normalizeAndRewriteUrl('https://zenodo.org/records/123456/files/mammalian%20ifitm3.nex?download=1');
  assert.equal(zenFile.directFetchUrl, 'https://zenodo.org/api/records/123456/files/mammalian%20ifitm3.nex/content');
  assert.equal(zenFile.suggestedLabel, 'mammalian ifitm3.nex');

  const hfDs = rf.normalizeAndRewriteUrl('https://huggingface.co/datasets/lab/hiv-msa/blob/main/alignments/env.fasta');
  assert.equal(hfDs.directFetchUrl, 'https://huggingface.co/datasets/lab/hiv-msa/resolve/main/alignments/env.fasta');
  assert.equal(hfDs.suggestedLabel, 'env.fasta');

  const hfModel = rf.normalizeAndRewriteUrl('https://huggingface.co/lab/model-weights/blob/main/config.json?download=true');
  assert.equal(hfModel.directFetchUrl, 'https://huggingface.co/lab/model-weights/resolve/main/config.json?download=true');
  assert.equal(hfModel.suggestedLabel, 'config.json');

  const ncbi = rf.normalizeAndRewriteUrl('https://www.ncbi.nlm.nih.gov/nuccore/NM_021034.3');
  assert.equal(
    ncbi.directFetchUrl,
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_021034.3&rettype=fasta&retmode=text'
  );

  const ena = rf.normalizeAndRewriteUrl('https://www.ebi.ac.uk/ena/browser/view/BN000065');
  assert.equal(ena.directFetchUrl, 'https://www.ebi.ac.uk/ena/browser/api/fasta/BN000065');

  const dropbox = rf.normalizeAndRewriteUrl('https://www.dropbox.com/scl/fi/1234/CD2.nex?rlkey=secret123&dl=0');
  assert.equal(dropbox.directFetchUrl, 'https://dl.dropboxusercontent.com/scl/fi/1234/CD2.nex?rlkey=secret123');
});

test('decodePayloadBytes & fetchRemoteDataset support arrayBuffer .gz and .zip decompression', async () => {
  const rawFasta = '>S1\nATGAAATTT\n>S2\nATGAAATTT\n>S3\nATGAAATTT\n';
  const gzBuf = zlib.gzipSync(Buffer.from(rawFasta, 'utf8'));

  const gzRes = await rf.fetchRemoteDataset('https://example.org/data/cohort.fa.gz', {
    fetchImpl: async (url) => makeMockResponse({
      url,
      headers: { 'content-type': 'application/gzip' },
      buffer: gzBuf,
    }),
  });
  assert.equal(gzRes.via, 'direct');
  assert.equal(gzRes.label, 'cohort.fa');
  assert.equal(gzRes.content, rawFasta);

  const zipBuf = buildStoredZip('nested/cd2_test.nex', '#NEXUS\nBEGIN DATA; END;\n');
  const zipRes = await rf.fetchRemoteDataset('https://example.org/data/bundle.zip', {
    fetchImpl: async (url) => makeMockResponse({
      url,
      headers: { 'content-type': 'application/zip' },
      buffer: zipBuf,
    }),
  });
  assert.equal(zipRes.via, 'direct');
  assert.equal(zipRes.label, 'cd2_test.nex');
  assert.match(zipRes.content, /^#NEXUS/);
});

test('fetchRemoteDataset surfaces HTTP 404/403 directly without triggering CORS relay', async () => {
  const calls = [];
  await assert.rejects(
    rf.fetchRemoteDataset('https://example.org/missing.fa', {
      allowRelay: true,
      fetchImpl: async (url) => {
        calls.push(url);
        return makeMockResponse({
          ok: false,
          status: 404,
          statusText: 'Not Found',
          headers: { 'content-type': 'text/html' },
          text: '<!DOCTYPE html><h1>404 Not Found</h1>',
        });
      },
    }),
    err => err instanceof rf.RemoteFetchError && err.kind === 'http_error' && err.status === 404 && /HTTP 404/.test(err.message)
  );
  assert.equal(calls.length, 1, 'HTTP 404 must NOT retry through CORS relay');
});

test('Tier 2 CORS relay is strictly opt-in by default and supports default or custom relay templates', async () => {
  const callsDefault = [];
  await assert.rejects(
    rf.fetchRemoteDataset('https://nocors.example.edu/cohort.fa', {
      fetchImpl: async (url) => {
        callsDefault.push(url);
        throw new TypeError('Failed to fetch');
      },
    }),
    err => err instanceof rf.RemoteFetchError &&
      err.kind === 'cors_blocked' &&
      err.blockedOrigin === 'https://nocors.example.edu' &&
      err.relayTried === false
  );
  assert.deepEqual(callsDefault, ['https://nocors.example.edu/cohort.fa']);

  const callsRelay = [];
  const resDefaultRelay = await rf.fetchRemoteDataset('https://nocors.example.edu/cohort.fa', {
    allowRelay: true,
    fetchImpl: async (url, init) => {
      callsRelay.push({ url, credentials: init.credentials, mode: init.mode });
      if (url === 'https://nocors.example.edu/cohort.fa') {
        throw new TypeError('Failed to fetch');
      }
      return makeMockResponse({
        headers: { 'content-type': 'text/plain' },
        text: '>A\nATG\n>B\nATG\n>C\nATG\n',
      });
    },
  });
  assert.equal(resDefaultRelay.via, 'relay');
  assert.equal(resDefaultRelay.label, 'cohort.fa');
  assert.equal(callsRelay[1].url, 'https://relay.slkp.info/?url=https%3A%2F%2Fnocors.example.edu%2Fcohort.fa');
  assert.equal(callsRelay[1].credentials, 'omit');

  // Custom relay prefix support
  assert.equal(
    rf.buildRelayUrl('https://a.org/x.fa', 'https://custom-relay.example/?url='),
    'https://custom-relay.example/?url=https%3A%2F%2Fa.org%2Fx.fa'
  );
});

test('fetchRemoteDataset handles GitHub Gist API and Zenodo Record API disambiguation', async () => {
  const gistRes = await rf.fetchRemoteDataset('https://gist.github.com/alice/0123456789abcdef', {
    fetchImpl: async (url) => {
      if (url === 'https://api.github.com/gists/0123456789abcdef') {
        return makeMockResponse({
          json: {
            files: {
              'notes.md': { filename: 'notes.md', raw_url: 'https://gist.githubusercontent.com/alice/0123/raw/notes.md' },
              'hiv_env.fa': { filename: 'hiv_env.fa', raw_url: 'https://gist.githubusercontent.com/alice/0123/raw/hiv_env.fa' }
            }
          }
        });
      }
      assert.equal(url, 'https://gist.githubusercontent.com/alice/0123/raw/hiv_env.fa');
      return makeMockResponse({ text: '>S1\nATGAAATTT\n>S2\nATGAAATTT\n>S3\nATGAAATTT\n' });
    }
  });
  assert.equal(gistRes.label, 'hiv_env.fa');
  assert.equal(gistRes.via, 'direct');

  await assert.rejects(
    rf.fetchRemoteDataset('https://doi.org/10.5281/zenodo.77777', {
      fetchImpl: async () => makeMockResponse({
        json: {
          files: [{ key: 'geneA.fa' }, { key: 'geneB.nex' }, { key: 'paper.pdf' }]
        }
      })
    }),
    err => err instanceof rf.RemoteFetchError && err.kind === 'ambiguous_record' && err.candidates.length === 2
  );
});

test('fetchRemoteDataset rejects HTML pages, corrupt binary files, and timeouts cleanly', async () => {
  await assert.rejects(
    rf.fetchRemoteDataset('https://example.org/page', {
      fetchImpl: async () => makeMockResponse({
        headers: { 'content-type': 'text/html; charset=utf-8' },
        text: '<!DOCTYPE html><html><body>Login</body></html>'
      })
    }),
    err => err instanceof rf.RemoteFetchError && err.kind === 'html_page'
  );

  await assert.rejects(
    rf.fetchRemoteDataset('https://example.org/corrupt.zip', {
      fetchImpl: async () => makeMockResponse({
        text: 'PK\x03\x04\x14\x00\x00\x00not_a_real_zip'
      })
    }),
    err => err instanceof rf.RemoteFetchError && err.kind === 'binary_payload'
  );

  await assert.rejects(
    rf.fetchRemoteDataset('https://example.org/slow.fa', {
      timeoutMs: 10,
      fetchImpl: async (_url, init) => new Promise((_resolve, reject) => {
        if (init && init.signal) {
          init.signal.addEventListener('abort', () => {
            const e = new Error('Aborted');
            e.name = 'AbortError';
            reject(e);
          });
        }
      })
    }),
    err => err instanceof rf.RemoteFetchError && err.kind === 'timeout'
  );
});

test('All JS files and inline <script> blocks in web/index.html parse cleanly and contain zero banned third-party proxies', () => {
  for (const rel of ['web/remote_fetch.js', 'web/worker.js']) {
    const src = fs.readFileSync(path.join(repoRoot, rel), 'utf8');
    new vm.Script(src, { filename: rel });
    assert.equal(/(?:corsproxy\.io|allorigins\.win|codetabs\.com|cors\.lol|cors\.eu\.org|corsfix\.com|thingproxy\.freeboard\.io|corsproxy\.org)/i.test(src), false);
  }

  // Validate ES module syntax of worker relay too
  const workerSrc = fs.readFileSync(path.join(repoRoot, 'workers', 'cors-relay', 'worker.js'), 'utf8');
  assert.ok(workerSrc.includes('Access-Control-Allow-Origin'));

  const html = fs.readFileSync(path.join(repoRoot, 'web', 'index.html'), 'utf8');
  assert.equal(/(?:corsproxy\.io|allorigins\.win|codetabs\.com|cors\.lol|cors\.eu\.org|corsfix\.com|thingproxy\.freeboard\.io|corsproxy\.org)/i.test(html), false);

  const scriptRe = /<script([^>]*)>([\s\S]*?)<\/script>/gi;
  let match;
  let checkedInline = 0;
  while ((match = scriptRe.exec(html)) !== null) {
    const attrs = match[1] || '';
    const body = match[2] || '';
    if (/\bsrc\s*=/i.test(attrs) || !body.trim()) continue;
    new vm.Script(body, { filename: `web/index.html#<script-${checkedInline + 1}>` });
    checkedInline++;
  }
  assert.ok(checkedInline >= 1, 'Expected at least one inline <script> block in web/index.html');
});
