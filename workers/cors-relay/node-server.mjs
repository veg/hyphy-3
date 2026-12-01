#!/usr/bin/env node
import http from 'node:http';
import { lookup } from 'node:dns/promises';
import { Readable } from 'node:stream';
import { handleRequest } from './worker.js';

const BIND_HOST = process.env.HOST || '127.0.0.1';
const BIND_PORT = Number(process.env.PORT || 8788);

async function resolveHostIps(hostname) {
  const entries = await lookup(hostname, { all: true, verbatim: true });
  return entries.map((e) => e.address);
}

const env = {
  ALLOWED_ORIGINS: process.env.ALLOWED_ORIGINS || '',
  MAX_BYTES: process.env.MAX_BYTES || '',
};

const server = http.createServer(async (req, res) => {
  try {
    const host = req.headers.host || `${BIND_HOST}:${BIND_PORT}`;
    const webUrl = `http://${host}${req.url || '/'}`;
    const headers = new Headers();
    for (const [k, v] of Object.entries(req.headers)) {
      if (Array.isArray(v)) {
        for (const item of v) headers.append(k, item);
      } else if (v !== undefined) {
        headers.set(k, String(v));
      }
    }

    const webReq = new Request(webUrl, {
      method: req.method || 'GET',
      headers,
    });

    const webRes = await handleRequest(webReq, env, { resolveHostIps });
    const outHeaders = {};
    for (const [k, v] of webRes.headers.entries()) {
      outHeaders[k] = v;
    }

    // Explicitly omit Content-Length / Content-Encoding so Node streams decompressed chunks safely
    delete outHeaders['content-length'];
    delete outHeaders['content-encoding'];
    delete outHeaders['transfer-encoding'];

    res.writeHead(webRes.status, outHeaders);
    if (!webRes.body || req.method === 'HEAD') {
      res.end();
      return;
    }

    const nodeStream = Readable.fromWeb(webRes.body);
    nodeStream.on('error', () => {
      if (!res.headersSent) {
        res.statusCode = 413;
      }
      res.destroy();
    });
    nodeStream.pipe(res);
  } catch (_) {
    if (!res.headersSent) {
      res.writeHead(500, { 'Content-Type': 'application/json; charset=utf-8' });
      res.end(JSON.stringify({ error: 'Internal CORS relay error.' }));
    } else {
      res.destroy();
    }
  }
});

server.listen(BIND_PORT, BIND_HOST, () => {
  console.log(`WALRUS CORS relay listening on http://${BIND_HOST}:${BIND_PORT}`);
});
