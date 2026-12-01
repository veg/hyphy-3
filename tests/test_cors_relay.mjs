import test from 'node:test';
import assert from 'node:assert/strict';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);
const repoRoot = path.resolve(__dirname, '..');

const relayMod = await import(path.join(repoRoot, 'workers', 'cors-relay', 'worker.js'));
const { handleRequest } = relayMod;

const ALLOWED_ORIGIN = 'https://veg.github.io';

function makeRequest(targetUrl, { method = 'GET', origin = ALLOWED_ORIGIN, headers = {} } = {}) {
  const relayUrl = targetUrl
    ? `https://relay.slkp.info/?url=${encodeURIComponent(targetUrl)}`
    : 'https://relay.slkp.info/';
  const h = new Headers(headers);
  if (origin !== null) h.set('Origin', origin);
  return new Request(relayUrl, { method, headers: h });
}

test('CORS relay handles OPTIONS preflight and enforces strict origin allowlist', async () => {
  for (const origin of ['https://veg.github.io', 'http://localhost:8080', 'http://127.0.0.1:18900']) {
    const res = await handleRequest(makeRequest('', { method: 'OPTIONS', origin }), {});
    assert.equal(res.status, 204);
    assert.equal(res.headers.get('Access-Control-Allow-Origin'), origin);
    assert.equal(res.headers.get('Vary'), 'Origin');
    assert.equal(res.headers.get('X-Content-Type-Options'), 'nosniff');
    assert.match(res.headers.get('Access-Control-Allow-Methods') || '', /GET/);
  }

  for (const badOrigin of ['https://evil.example', 'https://veg.github.io.evil.com', null]) {
    const res = await handleRequest(
      makeRequest('https://example.org/a.fa', { method: 'GET', origin: badOrigin }),
      {},
      { fetchImpl: async () => { throw new Error('Should not fetch'); } }
    );
    assert.equal(res.status, 403);
    assert.equal(res.headers.get('Access-Control-Allow-Origin'), null);
  }
});

test('CORS relay enforces read-only HTTPS target policy', async () => {
  const postRes = await handleRequest(makeRequest('https://example.org/a.fa', { method: 'POST' }), {});
  assert.equal(postRes.status, 405);

  for (const badTarget of ['http://example.org/a.fa', 'https://user:pass@example.org/a.fa', 'https://example.org:8443/a.fa']) {
    const res = await handleRequest(
      makeRequest(badTarget),
      {},
      { fetchImpl: async () => { throw new Error('Should not fetch'); } }
    );
    assert.equal(res.status, 400, `Expected 400 for ${badTarget}`);
  }
});

test('CORS relay blocks SSRF targets by hostname, obfuscated IP, DNS lookup, and redirects', async () => {
  const ssrfHosts = [
    'https://127.0.0.1/seq.fa',
    'https://169.254.169.254/latest/meta-data/',
    'https://10.0.0.1/seq.fa',
    'https://172.16.0.1/seq.fa',
    'https://192.168.1.1/seq.fa',
    'https://100.64.0.1/seq.fa',
    'https://[::1]/seq.fa',
    'https://localhost/seq.fa',
    'https://sub.localhost/seq.fa',
    'https://nas.local/seq.fa',
    'https://svc.internal/seq.fa',
    'https://metadata.google.internal/computeMetadata/v1/',
    'https://2130706433/seq.fa',
    'https://0x7f000001/seq.fa',
  ];

  for (const url of ssrfHosts) {
    const res = await handleRequest(
      makeRequest(url),
      {},
      { fetchImpl: async () => { throw new Error(`SSRF URL reached fetch: ${url}`); } }
    );
    assert.equal(res.status, 403, `Expected 403 for SSRF URL ${url}, got ${res.status}`);
  }

  for (const badIps of [['10.0.0.5'], ['::ffff:127.0.0.1'], ['::1']]) {
    const res = await handleRequest(
      makeRequest('https://rebind.example.org/seq.fa'),
      {},
      {
        resolveHostIps: async () => badIps,
        fetchImpl: async () => { throw new Error('DNS-rebind target reached fetch'); },
      }
    );
    assert.equal(res.status, 403);
  }

  // 302 redirect to link-local metadata IP must be blocked on redirect hop
  const redirPrivate = await handleRequest(
    makeRequest('https://public.example.org/start.fa'),
    {},
    {
      resolveHostIps: async (host) => (host === 'public.example.org' ? ['93.184.216.34'] : ['169.254.169.254']),
      fetchImpl: async () => new Response(null, {
        status: 302,
        headers: { Location: 'https://169.254.169.254/latest/meta-data/' },
      }),
    }
  );
  assert.equal(redirPrivate.status, 403);

  // 302 downgrade to http:// must be blocked
  const redirHttp = await handleRequest(
    makeRequest('https://public.example.org/start.fa'),
    {},
    {
      resolveHostIps: async () => ['93.184.216.34'],
      fetchImpl: async () => new Response(null, {
        status: 302,
        headers: { Location: 'http://public.example.org/downgraded.fa' },
      }),
    }
  );
  assert.equal(redirHttp.status, 400);
});

test('CORS relay enforces MAX_BYTES pre-check and streaming byte cap', async () => {
  const precheckRes = await handleRequest(
    makeRequest('https://public.example.org/huge.fa'),
    { MAX_BYTES: '1024' },
    {
      resolveHostIps: async () => ['93.184.216.34'],
      fetchImpl: async () => new Response('ok', {
        status: 200,
        headers: { 'Content-Length': '4096' },
      }),
    }
  );
  assert.equal(precheckRes.status, 413);

  // Oversized chunked stream without Content-Length aborts mid-stream
  const stream = new ReadableStream({
    start(controller) {
      controller.enqueue(new Uint8Array(700).fill(65));
      controller.enqueue(new Uint8Array(700).fill(65));
      controller.close();
    },
  });
  const chunkedRes = await handleRequest(
    makeRequest('https://public.example.org/chunked.fa'),
    { MAX_BYTES: '1024' },
    {
      resolveHostIps: async () => ['93.184.216.34'],
      fetchImpl: async () => new Response(stream, {
        status: 200,
        headers: { 'Content-Type': 'text/plain' },
      }),
    }
  );
  assert.equal(chunkedRes.status, 200);
  await assert.rejects(chunkedRes.text(), /exceeded 1024 byte limit/i);
});

test('CORS relay prevents gzip Content-Length truncation trap and strips client auth', async () => {
  const bigFasta = '>T1\n' + 'ATG'.repeat(29215) + '\n';
  assert.equal(bigFasta.length, 87650);

  let seenUpstreamHeaders = null;
  const req = makeRequest('https://public.example.org/compressed.fa', {
    headers: {
      Cookie: 'secret=do-not-forward',
      Authorization: 'Bearer do-not-forward',
      Accept: 'text/plain',
    },
  });

  // Construct mock response with stale compressed Content-Length: 6097 + Content-Encoding: gzip
  const mockHeaders = new Headers({
    'Content-Type': 'text/plain; charset=utf-8',
    'Content-Length': '6097',
    'Content-Encoding': 'gzip',
    'Transfer-Encoding': 'chunked',
  });
  const bodyStream = new ReadableStream({
    start(controller) {
      controller.enqueue(new TextEncoder().encode(bigFasta));
      controller.close();
    },
  });

  const relayRes = await handleRequest(
    req,
    {},
    {
      resolveHostIps: async () => ['93.184.216.34'],
      fetchImpl: async (_url, init) => {
        seenUpstreamHeaders = init.headers;
        return {
          status: 200,
          headers: mockHeaders,
          body: bodyStream,
        };
      },
    }
  );

  assert.equal(seenUpstreamHeaders.get('Cookie'), null);
  assert.equal(seenUpstreamHeaders.get('Authorization'), null);
  assert.equal(relayRes.status, 200);
  assert.equal(relayRes.headers.get('Access-Control-Allow-Origin'), ALLOWED_ORIGIN);
  assert.equal(relayRes.headers.get('Vary'), 'Origin');
  assert.equal(relayRes.headers.get('Content-Length'), null);
  assert.equal(relayRes.headers.get('Content-Encoding'), null);
  assert.equal(relayRes.headers.get('Transfer-Encoding'), null);

  const delivered = await relayRes.text();
  assert.equal(delivered.length, 87650);
  assert.equal(delivered, bigFasta);
});
