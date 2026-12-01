const DEFAULT_ALLOWED_ORIGINS = [
  'https://veg.github.io',
  'https://spond.github.io',
  'https://hyphy.org',
  'https://www.hyphy.org',
  'https://datamonkey.org',
  'https://www.datamonkey.org',
];

const DEFAULT_MAX_BYTES = 25 * 1024 * 1024;
const MAX_REDIRECTS = 5;
const LOCALHOST_ORIGIN_RE = /^http:\/\/(?:localhost|127\.0\.0\.1)(?::\d{1,5})?$/i;

const FORWARDED_UPSTREAM_HEADERS = [
  'content-type',
  'content-disposition',
  'cache-control',
  'etag',
  'last-modified',
  'accept-ranges',
  'content-range',
];

export function parseAllowedOrigins(env) {
  const raw = env && typeof env.ALLOWED_ORIGINS === 'string' ? env.ALLOWED_ORIGINS.trim() : '';
  if (!raw) return DEFAULT_ALLOWED_ORIGINS.slice();
  return raw
    .split(',')
    .map((s) => s.trim())
    .filter(Boolean);
}

export function isOriginAllowed(origin, env) {
  if (!origin) return false;
  if (LOCALHOST_ORIGIN_RE.test(origin)) return true;
  const allowlist = parseAllowedOrigins(env);
  return allowlist.includes(origin);
}

export function corsHeadersForOrigin(origin) {
  return {
    'Access-Control-Allow-Origin': origin,
    'Access-Control-Allow-Methods': 'GET, HEAD, OPTIONS',
    'Access-Control-Allow-Headers': 'Accept, Range',
    'Access-Control-Max-Age': '86400',
    Vary: 'Origin',
    'X-Content-Type-Options': 'nosniff',
  };
}

export function isPrivateIpv4Octets(a, b) {
  if (a === 0) return true; // 0.0.0.0/8 ("this host")
  if (a === 10) return true; // 10.0.0.0/8 (RFC 1918)
  if (a === 127) return true; // 127.0.0.0/8 (loopback)
  if (a === 169 && b === 254) return true; // 169.254.0.0/16 (link-local & cloud metadata)
  if (a === 172 && b >= 16 && b <= 31) return true; // 172.16.0.0/12 (RFC 1918)
  if (a === 192 && b === 168) return true; // 192.168.0.0/16 (RFC 1918)
  if (a === 100 && b >= 64 && b <= 127) return true; // 100.64.0.0/10 (CGNAT)
  if (a === 198 && (b === 18 || b === 19)) return true; // 198.18.0.0/15 (benchmarking)
  if (a >= 224) return true; // Multicast & reserved (>=224.0.0.0)
  return false;
}

export function isPrivateIp(addr) {
  const ip = String(addr || '').trim().toLowerCase().replace(/^\[|\]$/g, '').split('%')[0];
  if (!ip) return true;

  // Handle IPv4-mapped IPv6 addresses like ::ffff:127.0.0.1 or ::ffff:7f00:0001
  if (ip.startsWith('::ffff:')) {
    const tail = ip.slice(7);
    if (tail.includes('.')) {
      return isPrivateIp(tail);
    }
    const hexParts = tail.split(':');
    if (hexParts.length === 2) {
      const hi = parseInt(hexParts[0], 16);
      const lo = parseInt(hexParts[1], 16);
      if (!Number.isNaN(hi) && !Number.isNaN(lo)) {
        const a = (hi >> 8) & 0xff;
        const b = hi & 0xff;
        return isPrivateIpv4Octets(a, b);
      }
    }
  }

  // IPv6 literals
  if (ip.includes(':')) {
    if (ip === '::' || ip === '::1') return true;
    const firstWordHex = ip.split(':')[0] || '0';
    const firstWord = parseInt(firstWordHex, 16);
    if (Number.isNaN(firstWord)) return true;
    if ((firstWord & 0xfe00) === 0xfc00) return true; // fc00::/7 Unique Local
    if ((firstWord & 0xffc0) === 0xfe80) return true; // fe80::/10 Link-Local
    if ((firstWord & 0xff00) === 0xff00) return true; // ff00::/8 Multicast
    return false;
  }

  const parts = ip.split('.');
  if (parts.length !== 4) return true;
  const nums = parts.map((p) => (/^\d{1,3}$/.test(p) ? Number(p) : -1));
  if (nums.some((n) => n < 0 || n > 255)) return true;
  return isPrivateIpv4Octets(nums[0], nums[1]);
}

function isSuspiciousNumericOrIpHost(hostname) {
  const h = hostname.toLowerCase();
  // Pure integer or hex integer hostnames (e.g., 2130706433 or 0x7f000001)
  if (/^\d+$/.test(h) || /^0x[0-9a-f]+$/i.test(h)) return true;

  const parts = h.split('.');
  // Dotted numeric shorthand (127.1, 10.1), octal (0177.0.0.1), or hex octets (0x7f.0.0.1)
  if (parts.length <= 4 && parts.every((p) => /^(?:0x[0-9a-f]+|0[0-7]*|\d+)$/i.test(p))) {
    if (parts.length !== 4) return true;
    if (parts.some((p) => /^0x/i.test(p) || (p.length > 1 && p.startsWith('0')))) return true;
    const nums = parts.map((p) => Number(p));
    if (nums.some((n) => Number.isNaN(n) || n < 0 || n > 255)) return true;
    return isPrivateIpv4Octets(nums[0], nums[1]);
  }
  return false;
}

export async function validateTargetUrl(urlStr, opts = {}) {
  const raw = String(urlStr || '').trim();
  if (!raw || raw.length > 4096) {
    return { ok: false, status: 400, error: 'Missing or invalid target URL.' };
  }

  let parsed;
  try {
    parsed = new URL(raw);
  } catch (_) {
    return { ok: false, status: 400, error: 'Malformed target URL.' };
  }

  if (parsed.protocol !== 'https:') {
    return { ok: false, status: 400, error: 'Only https:// target URLs are permitted.' };
  }

  if (parsed.username || parsed.password) {
    return { ok: false, status: 400, error: 'Embedded URL credentials are not permitted.' };
  }

  if (parsed.port && parsed.port !== '443') {
    return { ok: false, status: 400, error: 'Only standard HTTPS port 443 is permitted.' };
  }

  const host = (parsed.hostname || '').toLowerCase().replace(/\.+$/, '');
  if (!host) {
    return { ok: false, status: 400, error: 'Target URL is missing a hostname.' };
  }

  if (
    host === 'localhost' ||
    host.endsWith('.localhost') ||
    host.endsWith('.local') ||
    host.endsWith('.internal') ||
    host.endsWith('.home.arpa') ||
    host === 'metadata.google.internal' ||
    host === 'metadata'
  ) {
    return { ok: false, status: 403, error: 'Access to local or internal hosts is blocked.' };
  }

  if (host.startsWith('[') || host.includes(':')) {
    return { ok: false, status: 403, error: 'Direct IPv6 literal targets are blocked.' };
  }

  if (isSuspiciousNumericOrIpHost(host)) {
    return { ok: false, status: 403, error: 'Access to private, loopback, or obfuscated IP addresses is blocked.' };
  }

  if (typeof opts.resolveHostIps === 'function') {
    let addrs = [];
    try {
      addrs = await opts.resolveHostIps(host);
    } catch (_) {
      return { ok: false, status: 502, error: 'Failed to resolve target hostname.' };
    }
    if (!Array.isArray(addrs) || addrs.length === 0 || addrs.some((ip) => isPrivateIp(ip))) {
      return { ok: false, status: 403, error: 'Resolved target address points to a private or non-public network.' };
    }
  }

  return { ok: true, url: parsed };
}

export function createByteLimitTransform(maxBytes) {
  let seen = 0;
  return new TransformStream({
    transform(chunk, controller) {
      const len = chunk && typeof chunk.byteLength === 'number' ? chunk.byteLength : chunk.length || 0;
      seen += len;
      if (seen > maxBytes) {
        controller.error(new Error(`Upstream response exceeded ${maxBytes} byte limit.`));
        return;
      }
      controller.enqueue(chunk);
    },
  });
}

function jsonErrorResponse(status, message, corsHeaders) {
  const headers = Object.assign(
    {
      'Content-Type': 'application/json; charset=utf-8',
      'Cache-Control': 'no-store',
    },
    corsHeaders || {}
  );
  if (!headers['X-Content-Type-Options']) {
    headers['X-Content-Type-Options'] = 'nosniff';
  }
  return new Response(JSON.stringify({ error: message }), { status, headers });
}

export async function handleRequest(request, env = {}, runtime = {}) {
  const origin = request.headers.get('Origin') || '';
  if (!isOriginAllowed(origin, env)) {
    // Reject disallowed or missing Origin with NO Access-Control-Allow-Origin header
    return jsonErrorResponse(403, 'Origin not permitted by CORS relay policy.', {});
  }

  const corsHeaders = corsHeadersForOrigin(origin);
  const method = String(request.method || 'GET').toUpperCase();

  if (method === 'OPTIONS') {
    return new Response(null, { status: 204, headers: corsHeaders });
  }

  if (method !== 'GET' && method !== 'HEAD') {
    return jsonErrorResponse(405, 'Only GET, HEAD, and OPTIONS methods are supported.', corsHeaders);
  }

  let reqUrl;
  try {
    reqUrl = new URL(request.url);
  } catch (_) {
    return jsonErrorResponse(400, 'Malformed relay request URL.', corsHeaders);
  }

  const targetParam = reqUrl.searchParams.get('url');
  if (!targetParam) {
    return jsonErrorResponse(400, 'Missing ?url=<https-url> query parameter.', corsHeaders);
  }

  const fetchImpl = runtime.fetchImpl || fetch;
  const resolveHostIps = runtime.resolveHostIps || env.resolveHostIps;
  const maxBytes = Number(env.MAX_BYTES) > 0 ? Number(env.MAX_BYTES) : DEFAULT_MAX_BYTES;

  let currentUrl = targetParam;
  let upstreamResp = null;

  for (let hop = 0; hop <= MAX_REDIRECTS; hop++) {
    const check = await validateTargetUrl(currentUrl, { resolveHostIps });
    if (!check.ok) {
      return jsonErrorResponse(check.status, check.error, corsHeaders);
    }

    const upstreamHeaders = new Headers();
    const accept = request.headers.get('Accept');
    const range = request.headers.get('Range');
    if (accept) upstreamHeaders.set('Accept', accept);
    if (range) upstreamHeaders.set('Range', range);
    upstreamHeaders.set('User-Agent', 'WALRUS-CORS-Relay/1.0');
    // Explicitly never forward Cookie or Authorization upstream

    try {
      upstreamResp = await fetchImpl(check.url.toString(), {
        method,
        headers: upstreamHeaders,
        redirect: 'manual',
      });
    } catch (_) {
      return jsonErrorResponse(502, 'Upstream HTTPS fetch failed.', corsHeaders);
    }

    if ([301, 302, 303, 307, 308].includes(upstreamResp.status)) {
      const loc = upstreamResp.headers.get('Location');
      try {
        await upstreamResp.body?.cancel?.();
      } catch (_) {}
      if (!loc) {
        return jsonErrorResponse(502, 'Upstream redirect missing Location header.', corsHeaders);
      }
      if (hop === MAX_REDIRECTS) {
        return jsonErrorResponse(502, 'Exceeded maximum upstream redirects.', corsHeaders);
      }
      try {
        currentUrl = new URL(loc, check.url).toString();
      } catch (_) {
        return jsonErrorResponse(502, 'Malformed upstream redirect URL.', corsHeaders);
      }
      continue;
    }
    break;
  }

  const clRaw = upstreamResp.headers.get('Content-Length');
  if (clRaw && /^\d+$/.test(clRaw.trim()) && Number(clRaw.trim()) > maxBytes) {
    try {
      await upstreamResp.body?.cancel?.();
    } catch (_) {}
    return jsonErrorResponse(413, `Upstream payload exceeds ${Math.round(maxBytes / (1024 * 1024))} MiB limit.`, corsHeaders);
  }

  // Forward only safe metadata headers; NEVER forward Content-Length, Content-Encoding,
  // or Transfer-Encoding because fetch/Workers transparently decompress gzip/br bodies.
  const outHeaders = new Headers(corsHeaders);
  for (const name of FORWARDED_UPSTREAM_HEADERS) {
    const val = upstreamResp.headers.get(name);
    if (val) outHeaders.set(name, val);
  }

  if (method === 'HEAD' || !upstreamResp.body) {
    return new Response(null, { status: upstreamResp.status, headers: outHeaders });
  }

  const boundedStream = upstreamResp.body.pipeThrough(createByteLimitTransform(maxBytes));
  return new Response(boundedStream, {
    status: upstreamResp.status,
    headers: outHeaders,
  });
}

export default {
  fetch(request, env) {
    return handleRequest(request, env);
  },
};
