(function (root, factory) {
  if (typeof module === 'object' && module.exports) {
    module.exports = factory();
  } else {
    root.WalrusRemoteFetch = factory();
  }
})(typeof globalThis !== 'undefined' ? globalThis : this, function () {
  'use strict';

  const DEFAULT_CORS_RELAY_URL = 'https://relay.slkp.info/?url={url}';
  const STORAGE_KEY_RELAY_OPT_IN = 'walrus_cors_relay_opt_in';
  const STORAGE_KEY_RELAY_CUSTOM_URL = 'walrus_cors_relay_custom_url';
  const DEFAULT_TIMEOUT_MS = 25000;
  const MAX_DECOMPRESSED_BYTES = 36 * 1024 * 1024;

  const KNOWN_HOST_PREFIX_RE = /^(?:(?:www\.)?(?:github\.com|gitlab\.com|zenodo\.org|huggingface\.co|ncbi\.nlm\.nih\.gov|ebi\.ac\.uk|dropbox\.com)|raw\.githubusercontent\.com|gist\.github\.com|gist\.githubusercontent\.com|bitbucket\.org|eutils\.ncbi\.nlm\.nih\.gov|dl\.dropboxusercontent\.com|data\.hyphy\.org|osf\.io|pastebin\.com|doi\.org\/10\.5281\/zenodo\.)\//i;

  const PASTEBIN_RESERVED = new Set([
    'archive', 'trends', 'settings', 'messages', 'search', 'login',
    'signup', 'doc_api', 'faq', 'tools', 'languages', 'pro'
  ]);

  const SEQ_FILE_EXT_RE = /\.(?:fa|fas|fasta|fna|ffn|cds|nex|nexus|phy|phylip|aln|seq|json)$/i;
  const TEXT_OR_SEQ_EXT_RE = /\.(?:fa|fas|fasta|fna|ffn|cds|nex|nexus|phy|phylip|aln|seq|txt|json)$/i;
  const DOC_OR_ARCHIVE_RE = /(?:^readme|^license|\.(?:pdf|zip|tar|gz|tgz|bz2|xz|7z|rar|docx?|xlsx?|pptx?|png|jpe?g|gif|svg|bam|sam|cram|vcf|bcf|tar\.gz)$)/i;

  class RemoteFetchError extends Error {
    constructor(message, opts) {
      super(message);
      this.name = 'RemoteFetchError';
      const o = opts || {};
      this.kind = o.kind || 'http_error';
      this.originalUrl = o.originalUrl || '';
      this.attemptedUrl = o.attemptedUrl || '';
      this.blockedOrigin = o.blockedOrigin || '';
      this.status = typeof o.status === 'number' ? o.status : 0;
      this.suggestedLabel = o.suggestedLabel || 'remote_stream.fa';
      this.relayTried = !!o.relayTried;
      this.relayError = o.relayError || '';
      this.candidates = Array.isArray(o.candidates) ? o.candidates.slice() : [];
      this.candidateLinks = Array.isArray(o.candidateLinks) ? o.candidateLinks.slice() : [];
    }
  }

  function safeDecodeURIComponent(s) {
    try {
      return decodeURIComponent(String(s || ''));
    } catch (_) {
      return String(s || '');
    }
  }

  function pathBasename(pathStr) {
    const clean = String(pathStr || '').split(/[?#]/)[0].replace(/\/+$/, '');
    if (!clean) return '';
    const parts = clean.split('/');
    return safeDecodeURIComponent(parts[parts.length - 1] || '');
  }

  function sanitizeFilename(name, fallback) {
    const fb = fallback || 'remote_stream.fa';
    if (!name) return fb;
    const base = String(name).trim().split(/[\\/]/).pop() || '';
    const cleaned = base.replace(/[\x00-\x1f\x7f<>:"|?*]+/g, '_').trim();
    if (!cleaned || cleaned === '.' || cleaned === '..') return fb;
    return cleaned.slice(0, 140);
  }

  function isLoopbackHost(hostname) {
    const h = String(hostname || '').toLowerCase();
    return h === 'localhost' || h === '127.0.0.1' || h === '[::1]' || h === '::1';
  }

  function encodePathPreservingSlashes(pathStr) {
    return String(pathStr || '')
      .split('/')
      .map(function (seg) {
        return encodeURIComponent(safeDecodeURIComponent(seg));
      })
      .join('/');
  }

  function toGistFileSlug(filename) {
    return String(filename || '')
      .toLowerCase()
      .replace(/[^a-z0-9]+/g, '-')
      .replace(/^-+|-+$/g, '');
  }

  function stripOuterQuotesAndWhitespace(rawInput) {
    let s = String(rawInput == null ? '' : rawInput).trim();
    while (
      s.length >= 2 &&
      ((s.startsWith('"') && s.endsWith('"')) ||
        (s.startsWith("'") && s.endsWith("'")) ||
        (s.startsWith('`') && s.endsWith('`')) ||
        (s.startsWith('<') && s.endsWith('>')))
    ) {
      s = s.slice(1, -1).trim();
    }
    return s;
  }

  function safeOriginOf(urlStr) {
    try {
      return new URL(urlStr).origin;
    } catch (_) {
      return urlStr || 'remote host';
    }
  }

  function buildRelayUrl(targetUrl, customTemplateOrPrefix) {
    const tplRaw = stripOuterQuotesAndWhitespace(customTemplateOrPrefix || '') || DEFAULT_CORS_RELAY_URL;
    let parsedTpl;
    try {
      const probe = tplRaw.replace(/\{url\}/g, encodeURIComponent('https://example.org/test.fa'));
      parsedTpl = new URL(probe);
    } catch (_) {
      throw new RemoteFetchError('Custom CORS relay URL is invalid.', {
        kind: 'invalid_url',
        originalUrl: targetUrl
      });
    }
    const isSecureRelay =
      parsedTpl.protocol === 'https:' ||
      (parsedTpl.protocol === 'http:' && isLoopbackHost(parsedTpl.hostname));
    if (!isSecureRelay) {
      throw new RemoteFetchError('Custom CORS relay URL must use https:// (or http://localhost for local testing).', {
        kind: 'invalid_url',
        originalUrl: targetUrl
      });
    }
    if (parsedTpl.username || parsedTpl.password) {
      throw new RemoteFetchError('CORS relay URL must not contain embedded credentials.', {
        kind: 'invalid_url',
        originalUrl: targetUrl
      });
    }

    const encodedTarget = encodeURIComponent(targetUrl);
    if (/\{url\}/.test(tplRaw)) {
      return tplRaw.replace(/\{url\}/g, encodedTarget);
    }
    if (tplRaw.includes('?')) {
      return tplRaw + encodedTarget;
    }
    return tplRaw.replace(/\/+$/, '') + '/?url=' + encodedTarget;
  }

  function applyMixedContentPolicy(fetchUrl, relayUrl, pageProtocol) {
    let directFetchUrl = fetchUrl;
    let mixedContentUpgraded = false;
    try {
      const parsed = new URL(fetchUrl);
      if (
        String(pageProtocol || 'https:').toLowerCase() === 'https:' &&
        parsed.protocol === 'http:' &&
        !isLoopbackHost(parsed.hostname)
      ) {
        parsed.protocol = 'https:';
        directFetchUrl = parsed.toString();
        mixedContentUpgraded = true;
      }
    } catch (_) {}
    return {
      directFetchUrl,
      relayFallbackUrl: relayUrl || directFetchUrl,
      mixedContentUpgraded
    };
  }

  function normalizeAndRewriteUrl(rawInput, opts) {
    const options = opts || {};
    const pageProtocol = options.pageProtocol || (typeof window !== 'undefined' && window.location ? window.location.protocol : 'https:');
    let cleaned = stripOuterQuotesAndWhitespace(rawInput);
    if (!cleaned) {
      throw new RemoteFetchError('Please enter a URL to a sequence or WALRUS JSON file.', {
        kind: 'invalid_url',
        originalUrl: ''
      });
    }

    const hasAnyScheme = /^[a-zA-Z][a-zA-Z0-9+.-]*:/.test(cleaned);
    if (!hasAnyScheme && KNOWN_HOST_PREFIX_RE.test(cleaned)) {
      cleaned = 'https://' + cleaned;
    }

    let urlObj;
    try {
      urlObj = new URL(cleaned);
    } catch (_) {
      throw new RemoteFetchError('Invalid URL format. Enter a full HTTP or HTTPS link.', {
        kind: 'invalid_url',
        originalUrl: cleaned
      });
    }

    if (urlObj.protocol !== 'http:' && urlObj.protocol !== 'https:') {
      throw new RemoteFetchError(`Unsupported URL scheme "${urlObj.protocol}". Only HTTP and HTTPS URLs are allowed.`, {
        kind: 'invalid_url',
        originalUrl: urlObj.toString()
      });
    }

    if (urlObj.username || urlObj.password) {
      throw new RemoteFetchError('URLs containing embedded usernames or passwords are not permitted.', {
        kind: 'invalid_url',
        originalUrl: urlObj.toString()
      });
    }

    const originalUrl = urlObj.toString();
    const host = urlObj.hostname.toLowerCase();
    const pathname = urlObj.pathname || '/';

    let strategy = 'direct';
    let fetchUrl = originalUrl;
    let relayUrl = originalUrl;
    let apiUrl = '';
    let recordId = '';
    let fileSlug = '';
    let rewritten = false;
    let provider = '';
    let suggestedLabel = sanitizeFilename(pathBasename(pathname), 'remote_stream.fa');

    // 1. GitHub repository blob/raw -> raw.githubusercontent.com
    if (host === 'github.com' || host === 'www.github.com') {
      const ghMatch = pathname.match(/^\/([^/]+)\/([^/]+)\/(?:blob|raw)\/(.+)$/);
      if (ghMatch) {
        const owner = ghMatch[1];
        const repo = ghMatch[2];
        const rest = ghMatch[3];
        fetchUrl = `https://raw.githubusercontent.com/${owner}/${repo}/${rest}${urlObj.search}`;
        relayUrl = fetchUrl;
        suggestedLabel = sanitizeFilename(pathBasename(rest), 'github_stream.fa');
        rewritten = true;
        provider = 'GitHub Raw';
      }
    }
    // 2. GitHub Gists (raw -> gist.githubusercontent.com, viewer -> api.github.com/gists/<id>)
    else if (host === 'gist.github.com') {
      if (/\/raw(?:\/|$)/i.test(pathname)) {
        fetchUrl = `https://gist.githubusercontent.com${pathname}${urlObj.search}`;
        relayUrl = fetchUrl;
        const rawTail = pathBasename(pathname);
        suggestedLabel = (rawTail && rawTail.toLowerCase() !== 'raw')
          ? sanitizeFilename(rawTail, 'gist_stream.fa')
          : 'gist_stream.fa';
        rewritten = true;
        provider = 'GitHub Gist Raw';
      } else {
        const gistMatch = pathname.match(/^(?:\/[^/]+)?\/([0-9a-fA-F]{8,64})\/?$/);
        if (gistMatch) {
          const gistId = gistMatch[1];
          strategy = 'github_gist_api';
          apiUrl = `https://api.github.com/gists/${gistId}`;
          fetchUrl = apiUrl;
          relayUrl = originalUrl;
          fileSlug = urlObj.hash ? urlObj.hash.replace(/^#file-/, '').toLowerCase() : '';
          suggestedLabel = `gist_${gistId.slice(0, 8)}.fa`;
          rewritten = true;
          provider = 'GitHub Gist API';
        }
      }
    }
    // 3. GitLab.com blob/raw -> GitLab API v4 raw (CORS enabled)
    else if (host === 'gitlab.com' || host === 'www.gitlab.com') {
      const glDashMatch = pathname.match(/^\/(.+?)\/-\/(?:blob|raw)\/([^/]+)\/(.+)$/);
      const glLegacyMatch = !glDashMatch ? pathname.match(/^\/([^/]+\/[^/]+)\/(?:blob|raw)\/([^/]+)\/(.+)$/) : null;
      const glMatch = glDashMatch || glLegacyMatch;
      if (glMatch) {
        const nsProj = safeDecodeURIComponent(glMatch[1]);
        const ref = safeDecodeURIComponent(glMatch[2]);
        const filePath = safeDecodeURIComponent(glMatch[3]);
        fetchUrl = `https://gitlab.com/api/v4/projects/${encodeURIComponent(nsProj)}/repository/files/${encodeURIComponent(filePath)}/raw?ref=${encodeURIComponent(ref)}`;
        relayUrl = `https://gitlab.com/${glMatch[1]}/-/raw/${glMatch[2]}/${glMatch[3]}`;
        suggestedLabel = sanitizeFilename(pathBasename(filePath), 'gitlab_stream.fa');
        rewritten = true;
        provider = 'GitLab API';
      }
    }
    // 4. Bitbucket src/raw -> Bitbucket API v2
    else if (host === 'bitbucket.org' || host === 'www.bitbucket.org') {
      const bbMatch = pathname.match(/^\/([^/]+)\/([^/]+)\/(?:src|raw)\/([^/]+)\/(.+)$/);
      if (bbMatch) {
        const ws = encodeURIComponent(safeDecodeURIComponent(bbMatch[1]));
        const repo = encodeURIComponent(safeDecodeURIComponent(bbMatch[2]));
        const rev = encodeURIComponent(safeDecodeURIComponent(bbMatch[3]));
        const filePath = encodePathPreservingSlashes(bbMatch[4]);
        fetchUrl = `https://api.bitbucket.org/2.0/repositories/${ws}/${repo}/src/${rev}/${filePath}`;
        relayUrl = fetchUrl;
        suggestedLabel = sanitizeFilename(pathBasename(bbMatch[4]), 'bitbucket_stream.fa');
        rewritten = true;
        provider = 'Bitbucket API';
      }
    }
    // 5. Zenodo file links & bare record / DOI pages -> Zenodo REST API (CORS enabled)
    else if (host === 'zenodo.org' || host === 'www.zenodo.org') {
      const zenFileMatch = pathname.match(/^\/records?\/(\d+)\/files\/(.+?)\/?$/);
      const zenBareMatch = !zenFileMatch ? pathname.match(/^\/records?\/(\d+)\/?$/) : null;
      if (zenFileMatch) {
        recordId = zenFileMatch[1];
        const fileKey = safeDecodeURIComponent(zenFileMatch[2]);
        fetchUrl = `https://zenodo.org/api/records/${recordId}/files/${encodeURIComponent(fileKey)}/content`;
        relayUrl = fetchUrl;
        suggestedLabel = sanitizeFilename(pathBasename(fileKey), `zenodo_${recordId}.fa`);
        rewritten = true;
        provider = 'Zenodo API';
      } else if (zenBareMatch) {
        recordId = zenBareMatch[1];
        strategy = 'zenodo_record_api';
        apiUrl = `https://zenodo.org/api/records/${recordId}`;
        fetchUrl = apiUrl;
        relayUrl = originalUrl;
        suggestedLabel = `zenodo_${recordId}.fa`;
        rewritten = true;
        provider = 'Zenodo Record API';
      }
    }
    else if (host === 'doi.org' || host === 'dx.doi.org') {
      const doiMatch = pathname.match(/^\/10\.5281\/zenodo\.(\d+)\/?$/i);
      if (doiMatch) {
        recordId = doiMatch[1];
        strategy = 'zenodo_record_api';
        apiUrl = `https://zenodo.org/api/records/${recordId}`;
        fetchUrl = apiUrl;
        relayUrl = apiUrl;
        suggestedLabel = `zenodo_${recordId}.fa`;
        rewritten = true;
        provider = 'Zenodo DOI API';
      }
    }
    // 6. Hugging Face Hub /blob/ -> /resolve/
    else if (host === 'huggingface.co' || host === 'www.huggingface.co') {
      const hfMatch = pathname.match(/^\/((?:datasets\/|spaces\/)?[^/]+\/[^/]+)\/blob\/(.+)$/);
      if (hfMatch) {
        fetchUrl = `https://huggingface.co/${hfMatch[1]}/resolve/${hfMatch[2]}${urlObj.search}`;
        relayUrl = fetchUrl;
        suggestedLabel = sanitizeFilename(pathBasename(hfMatch[2]), 'huggingface_stream.fa');
        rewritten = true;
        provider = 'Hugging Face Resolve';
      }
    }
    // 7. NCBI nuccore viewer URL -> Entrez efetch CORS API
    else if (host === 'ncbi.nlm.nih.gov' || host === 'www.ncbi.nlm.nih.gov') {
      const ncbiMatch = pathname.match(/^\/nuccore\/([A-Za-z0-9_.,]+)\/?$/);
      if (ncbiMatch) {
        const acc = ncbiMatch[1];
        const firstAcc = acc.split(',')[0] || acc;
        fetchUrl = `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${encodeURIComponent(acc)}&rettype=fasta&retmode=text`;
        relayUrl = fetchUrl;
        suggestedLabel = sanitizeFilename(`${firstAcc}.fa`, 'ncbi_nuccore.fa');
        rewritten = true;
        provider = 'NCBI Entrez API';
      }
    }
    // 8. EMBL-EBI ENA browser URL -> ENA FASTA CORS API
    else if (host === 'ebi.ac.uk' || host === 'www.ebi.ac.uk') {
      const enaMatch = pathname.match(/^\/ena\/browser\/view\/([A-Za-z0-9_.,]+)\/?$/);
      if (enaMatch) {
        const acc = enaMatch[1];
        const firstAcc = acc.split(',')[0] || acc;
        fetchUrl = `https://www.ebi.ac.uk/ena/browser/api/fasta/${encodeURIComponent(acc)}`;
        relayUrl = fetchUrl;
        suggestedLabel = sanitizeFilename(`${firstAcc}.fa`, 'ena_sequence.fa');
        rewritten = true;
        provider = 'EMBL-EBI ENA API';
      }
    }
    // 9. Dropbox shared links -> dl.dropboxusercontent.com
    else if (host === 'dropbox.com' || host === 'www.dropbox.com') {
      const dbUrl = new URL(urlObj.toString());
      dbUrl.protocol = 'https:';
      dbUrl.hostname = 'dl.dropboxusercontent.com';
      dbUrl.searchParams.delete('dl');
      dbUrl.searchParams.delete('raw');
      dbUrl.hash = '';
      fetchUrl = dbUrl.toString();
      relayUrl = fetchUrl;
      suggestedLabel = sanitizeFilename(pathBasename(pathname), 'dropbox_stream.fa');
      rewritten = true;
      provider = 'Dropbox Direct';
    }
    // 10. OSF single-file links -> osf.io/download/<id>/
    else if (host === 'osf.io') {
      const osfMatch = pathname.match(/^\/([A-Za-z0-9]{5})\/?$/);
      if (osfMatch) {
        fetchUrl = `https://osf.io/download/${osfMatch[1]}/`;
        relayUrl = fetchUrl;
        suggestedLabel = `osf_${osfMatch[1]}.fa`;
        rewritten = true;
        provider = 'OSF Download';
      }
    }
    // 11. Pastebin -> pastebin.com/raw/<id>
    else if (host === 'pastebin.com' || host === 'www.pastebin.com') {
      const pbMatch = pathname.match(/^\/([A-Za-z0-9]{6,16})\/?$/);
      if (pbMatch && !PASTEBIN_RESERVED.has(pbMatch[1].toLowerCase())) {
        fetchUrl = `https://pastebin.com/raw/${pbMatch[1]}`;
        relayUrl = fetchUrl;
        suggestedLabel = `pastebin_${pbMatch[1]}.fa`;
        rewritten = true;
        provider = 'Pastebin Raw';
      }
    }

    if (!rewritten) {
      const zApiMatch = pathname.match(/^\/api\/records\/(\d+)\/files\/([^/]+)\/content\/?$/);
      const glApiMatch = pathname.match(/^\/api\/v4\/projects\/[^/]+\/repository\/files\/([^/]+)\/raw\/?$/);
      if (zApiMatch) {
        suggestedLabel = sanitizeFilename(safeDecodeURIComponent(zApiMatch[2]), `zenodo_${zApiMatch[1]}.fa`);
      } else if (glApiMatch) {
        suggestedLabel = sanitizeFilename(pathBasename(safeDecodeURIComponent(glApiMatch[1])), 'gitlab_stream.fa');
      } else if (/^\/entrez\/eutils\/efetch\.fcgi$/i.test(pathname)) {
        const idParam = urlObj.searchParams.get('id') || '';
        const firstId = idParam.split(',')[0].trim();
        if (firstId) suggestedLabel = sanitizeFilename(`${firstId}.fa`, 'ncbi_stream.fa');
      }
    }

    const mc = applyMixedContentPolicy(fetchUrl, relayUrl, pageProtocol);
    return {
      strategy,
      originalUrl,
      apiUrl,
      recordId,
      fileSlug,
      directFetchUrl: mc.directFetchUrl,
      relayFallbackUrl: mc.relayFallbackUrl,
      mixedContentUpgraded: mc.mixedContentUpgraded,
      rewritten,
      provider,
      suggestedLabel: suggestedLabel || 'remote_stream.fa'
    };
  }

  function extractFilename(contentDisposition, urlStr, fallbackLabel) {
    const fb = sanitizeFilename(fallbackLabel, 'remote_stream.fa');
    if (contentDisposition) {
      const utf8Match = contentDisposition.match(/filename\*\s*=\s*(?:UTF-8|utf-8)''([^;\r\n]+)/i);
      if (utf8Match && utf8Match[1]) {
        return sanitizeFilename(safeDecodeURIComponent(utf8Match[1].trim()), fb);
      }
      const quotedMatch = contentDisposition.match(/filename\s*=\s*"([^"\r\n]+)"/i);
      if (quotedMatch && quotedMatch[1]) {
        return sanitizeFilename(safeDecodeURIComponent(quotedMatch[1].trim()), fb);
      }
      const plainMatch = contentDisposition.match(/filename\s*=\s*([^;\r\n]+)/i);
      if (plainMatch && plainMatch[1]) {
        return sanitizeFilename(safeDecodeURIComponent(plainMatch[1].trim()), fb);
      }
    }
    if (fallbackLabel) {
      return fb;
    }
    try {
      const u = new URL(urlStr);
      const segments = u.pathname.split('/').filter(Boolean);
      const generic = new Set(['content', 'raw', 'efetch.fcgi', 'download']);
      for (let i = segments.length - 1; i >= 0; i--) {
        const seg = safeDecodeURIComponent(segments[i]);
        if (seg && !generic.has(seg.toLowerCase())) {
          return sanitizeFilename(seg, fb);
        }
      }
    } catch (_) {}
    return fb;
  }

  function validateFetchedText(content, contentType, attemptedUrl, suggestedLabel) {
    const text = String(content == null ? '' : content);
    if (!text.trim()) {
      throw new RemoteFetchError('Remote URL returned an empty response.', {
        kind: 'empty_payload',
        attemptedUrl: attemptedUrl || '',
        suggestedLabel: suggestedLabel || 'remote_stream.fa'
      });
    }

    const head = text.slice(0, 512);
    const hasNull = text.indexOf('\u0000') !== -1;
    const isBinaryMagic = /^(?:PK\x03\x04|%PDF-|PAR1|\u001f\u008b|\u001f\ufffd|\ufffdPNG|\x89PNG|BZh|\xfd7zXZ)/.test(head);
    const replacementCount = (head.match(/\ufffd/g) || []).length;
    if (hasNull || isBinaryMagic || replacementCount >= 8) {
      throw new RemoteFetchError(
        'Payload appears to be an unsupported binary format (e.g., PDF, Parquet, or unextracted archive) rather than plain-text sequence or JSON data.',
        {
          kind: 'binary_payload',
          attemptedUrl: attemptedUrl || '',
          suggestedLabel: suggestedLabel || 'remote_stream.fa'
        }
      );
    }

    const ct = String(contentType || '').toLowerCase();
    const isHtmlCt = /\btext\/html\b|\bapplication\/xhtml\+xml\b/i.test(ct);
    const isHtmlBody = /^\s*(?:<!--[\s\S]*?-->\s*)*(?:<!DOCTYPE\s+html\b|<html[\s>]|<head[\s>]|<body[\s>])/i.test(head);
    if (isHtmlCt || isHtmlBody) {
      throw new RemoteFetchError(
        'Remote URL returned an HTML web page (landing, preview, or login page) rather than a raw FASTA, NEXUS, or JSON file.',
        {
          kind: 'html_page',
          attemptedUrl: attemptedUrl || '',
          suggestedLabel: suggestedLabel || 'remote_stream.fa'
        }
      );
    }

    return text;
  }

  async function decompressWithStream(u8, format, maxBytes) {
    if (typeof DecompressionStream !== 'function' || typeof Response !== 'function') {
      throw new Error(`Browser does not support DecompressionStream(${format})`);
    }
    const ds = new DecompressionStream(format);
    const writer = ds.writable.getWriter();
    const writePromise = writer.write(u8).then(() => writer.close());
    const reader = ds.readable.getReader();
    const chunks = [];
    let total = 0;

    try {
      while (true) {
        const step = await reader.read();
        if (step.done) break;
        const val = step.value;
        total += val.byteLength;
        if (total > maxBytes) {
          await reader.cancel().catch(() => {});
          throw new Error(`Decompressed payload exceeds ${Math.round(maxBytes / (1024 * 1024))} MiB limit.`);
        }
        chunks.push(val);
      }
      await writePromise;
    } catch (err) {
      await reader.cancel().catch(() => {});
      throw err;
    }

    const out = new Uint8Array(total);
    let offset = 0;
    for (const c of chunks) {
      out.set(c, offset);
      offset += c.byteLength;
    }
    return out;
  }

  async function extractSingleZipEntry(u8, maxBytes, attemptedUrl, suggestedLabel) {
    const dv = new DataView(u8.buffer, u8.byteOffset, u8.byteLength);
    let eocdOffset = -1;
    const minOff = Math.max(0, u8.length - 65557);
    for (let i = u8.length - 22; i >= minOff; i--) {
      if (dv.getUint32(i, true) === 0x06054b50) {
        eocdOffset = i;
        break;
      }
    }
    if (eocdOffset === -1) {
      throw new RemoteFetchError('ZIP archive could not be parsed (missing central directory). Extract locally and upload.', {
        kind: 'binary_payload',
        attemptedUrl,
        suggestedLabel
      });
    }

    const totalEntries = dv.getUint16(eocdOffset + 10, true);
    const cdSize = dv.getUint32(eocdOffset + 12, true);
    const cdOffset = dv.getUint32(eocdOffset + 16, true);
    if (cdOffset + cdSize > u8.length) {
      throw new RemoteFetchError('ZIP archive header is truncated.', {
        kind: 'binary_payload',
        attemptedUrl,
        suggestedLabel
      });
    }

    const decoder = new TextDecoder('utf-8');
    const entries = [];
    let ptr = cdOffset;
    for (let idx = 0; idx < totalEntries && ptr + 46 <= cdOffset + cdSize; idx++) {
      if (dv.getUint32(ptr, true) !== 0x02014b50) break;
      const method = dv.getUint16(ptr + 10, true);
      const compSize = dv.getUint32(ptr + 20, true);
      const uncompSize = dv.getUint32(ptr + 24, true);
      const nameLen = dv.getUint16(ptr + 28, true);
      const extraLen = dv.getUint16(ptr + 30, true);
      const commentLen = dv.getUint16(ptr + 32, true);
      const localHdrOff = dv.getUint32(ptr + 42, true);
      const name = decoder.decode(u8.subarray(ptr + 46, ptr + 46 + nameLen));
      ptr += 46 + nameLen + extraLen + commentLen;

      if (!name || name.endsWith('/') || name.startsWith('__MACOSX/')) continue;
      const base = pathBasename(name);
      if (!base || base.startsWith('.')) continue;
      entries.push({ name, base, method, compSize, uncompSize, localHdrOff });
    }

    let candidates = entries.filter((e) => SEQ_FILE_EXT_RE.test(e.base) && !DOC_OR_ARCHIVE_RE.test(e.base));
    if (!candidates.length) {
      candidates = entries.filter((e) => /\.txt$/i.test(e.base) && !DOC_OR_ARCHIVE_RE.test(e.base));
    }
    if (!candidates.length) {
      candidates = entries.filter((e) => !DOC_OR_ARCHIVE_RE.test(e.base));
    }

    if (!candidates.length) {
      throw new RemoteFetchError('ZIP archive contains no recognized sequence or WALRUS JSON files.', {
        kind: 'binary_payload',
        attemptedUrl,
        suggestedLabel
      });
    }
    if (candidates.length > 1) {
      throw new RemoteFetchError(
        `ZIP archive contains multiple candidate files (${candidates.map((c) => c.base).slice(0, 6).join(', ')}). Extract locally and upload the desired file.`,
        {
          kind: 'binary_payload',
          attemptedUrl,
          suggestedLabel,
          candidates: candidates.map((c) => c.base)
        }
      );
    }

    const chosen = candidates[0];
    if (chosen.uncompSize > maxBytes || chosen.compSize > maxBytes) {
      throw new RemoteFetchError(`ZIP entry "${chosen.base}" exceeds ${Math.round(maxBytes / (1024 * 1024))} MiB limit.`, {
        kind: 'binary_payload',
        attemptedUrl,
        suggestedLabel: chosen.base
      });
    }
    if (chosen.localHdrOff + 30 > u8.length || dv.getUint32(chosen.localHdrOff, true) !== 0x04034b50) {
      throw new RemoteFetchError('ZIP local entry header is invalid.', {
        kind: 'binary_payload',
        attemptedUrl,
        suggestedLabel
      });
    }
    const lNameLen = dv.getUint16(chosen.localHdrOff + 26, true);
    const lExtraLen = dv.getUint16(chosen.localHdrOff + 28, true);
    const dataStart = chosen.localHdrOff + 30 + lNameLen + lExtraLen;
    if (dataStart + chosen.compSize > u8.length) {
      throw new RemoteFetchError('ZIP entry data is truncated.', {
        kind: 'binary_payload',
        attemptedUrl,
        suggestedLabel
      });
    }

    const compBytes = u8.subarray(dataStart, dataStart + chosen.compSize);
    let outBytes;
    if (chosen.method === 0) {
      outBytes = compBytes;
    } else if (chosen.method === 8) {
      try {
        outBytes = await decompressWithStream(compBytes, 'deflate-raw', maxBytes);
      } catch (err) {
        throw new RemoteFetchError(`Failed to inflate ZIP entry "${chosen.base}": ${err && err.message ? err.message : String(err)}`, {
          kind: 'binary_payload',
          attemptedUrl,
          suggestedLabel: chosen.base
        });
      }
    } else {
      throw new RemoteFetchError(`Unsupported ZIP compression method (${chosen.method}) for "${chosen.base}".`, {
        kind: 'binary_payload',
        attemptedUrl,
        suggestedLabel: chosen.base
      });
    }

    return {
      bytes: outBytes,
      entryName: sanitizeFilename(chosen.base, suggestedLabel)
    };
  }

  async function decodePayloadBytes(rawBuffer, contentType, attemptedUrl, fallbackLabel) {
    let label = sanitizeFilename(fallbackLabel, 'remote_stream.fa');
    let u8 = rawBuffer instanceof Uint8Array ? rawBuffer : new Uint8Array(rawBuffer || 0);
    if (!u8.byteLength) {
      throw new RemoteFetchError('Remote URL returned an empty response.', {
        kind: 'empty_payload',
        attemptedUrl: attemptedUrl || '',
        suggestedLabel: label
      });
    }

    // GZIP magic bytes (0x1f 0x8b)
    if (u8.byteLength >= 2 && u8[0] === 0x1f && u8[1] === 0x8b) {
      try {
        u8 = await decompressWithStream(u8, 'gzip', MAX_DECOMPRESSED_BYTES);
        if (/\.gz$/i.test(label) && label.length > 3) {
          label = sanitizeFilename(label.slice(0, -3), label);
        }
      } catch (err) {
        throw new RemoteFetchError(`Failed to decompress gzip payload: ${err && err.message ? err.message : String(err)}`, {
          kind: 'binary_payload',
          attemptedUrl: attemptedUrl || '',
          suggestedLabel: label
        });
      }
    }
    // ZIP magic bytes (PK\x03\x04)
    else if (u8.byteLength >= 4 && u8[0] === 0x50 && u8[1] === 0x4b && u8[2] === 0x03 && u8[3] === 0x04) {
      const extracted = await extractSingleZipEntry(u8, MAX_DECOMPRESSED_BYTES, attemptedUrl || '', label);
      u8 = extracted.bytes;
      label = extracted.entryName;
    }

    // Reject null bytes and known binary signatures (PDF, PNG, Parquet, BZip2, XZ) before text decoding
    const checkLen = Math.min(u8.byteLength, 65536);
    for (let i = 0; i < checkLen; i++) {
      if (u8[i] === 0) {
        throw new RemoteFetchError(
          'Remote URL returned binary data (null bytes) rather than plain-text sequence or JSON data.',
          {
            kind: 'binary_payload',
            attemptedUrl: attemptedUrl || '',
            suggestedLabel: label
          }
        );
      }
    }

    const decoder = new TextDecoder('utf-8', { fatal: false });
    const text = decoder.decode(u8);
    validateFetchedText(text, contentType || '', attemptedUrl || '', label);

    return {
      content: text,
      bytes: u8,
      label
    };
  }

  function isLikelyCorsOrNetworkError(err) {
    if (!err) return false;
    if (err.name === 'AbortError') return false;
    if (err instanceof TypeError || err.name === 'TypeError') return true;
    const msg = String(err.message || err).toLowerCase();
    return /failed to fetch|load failed|networkerror|network request failed|fetch failed|cors/.test(msg);
  }

  function makeTimeoutController(timeoutMs, externalSignal) {
    if (typeof AbortController === 'undefined') {
      return { signal: externalSignal, clear: function () {}, didTimeout: function () { return false; } };
    }
    const ctrl = new AbortController();
    let timedOut = false;
    const timer = setTimeout(function () {
      timedOut = true;
      try {
        ctrl.abort(new Error('Request timed out'));
      } catch (_) {
        ctrl.abort();
      }
    }, Math.max(1000, timeoutMs || DEFAULT_TIMEOUT_MS));

    let onExtAbort = null;
    if (externalSignal) {
      if (externalSignal.aborted) {
        clearTimeout(timer);
        ctrl.abort(externalSignal.reason);
      } else if (typeof externalSignal.addEventListener === 'function') {
        onExtAbort = function () {
          clearTimeout(timer);
          ctrl.abort(externalSignal.reason);
        };
        externalSignal.addEventListener('abort', onExtAbort, { once: true });
      }
    }

    return {
      signal: ctrl.signal,
      didTimeout: function () { return timedOut; },
      clear: function () {
        clearTimeout(timer);
        if (externalSignal && onExtAbort && typeof externalSignal.removeEventListener === 'function') {
          externalSignal.removeEventListener('abort', onExtAbort);
        }
      }
    };
  }

  async function readResponseBuffer(resp) {
    if (typeof resp.arrayBuffer === 'function') {
      return await resp.arrayBuffer();
    }
    const txt = await resp.text();
    return new TextEncoder().encode(txt).buffer;
  }

  async function fetchBytesWithOptInRelay(params) {
    const {
      fetchImpl,
      directUrl,
      relayUrl,
      originalUrl,
      suggestedLabel,
      rewritten,
      provider,
      allowRelay,
      customRelayUrl,
      timeoutMs,
      signal,
      onStatus
    } = params;

    const notify = typeof onStatus === 'function' ? onStatus : function () {};
    const tDirect = makeTimeoutController(timeoutMs, signal);

    try {
      const resp = await fetchImpl(directUrl, {
        method: 'GET',
        mode: 'cors',
        credentials: 'omit',
        signal: tDirect.signal
      });
      tDirect.clear();

      if (!resp.ok) {
        const errMsg = `HTTP ${resp.status} ${resp.statusText || ''}`.trim();
        throw new RemoteFetchError(errMsg, {
          kind: 'http_error',
          originalUrl,
          attemptedUrl: directUrl,
          status: resp.status,
          suggestedLabel
        });
      }

      const contentType = resp.headers && typeof resp.headers.get === 'function' ? (resp.headers.get('content-type') || '') : '';
      const contentDisp = resp.headers && typeof resp.headers.get === 'function' ? (resp.headers.get('content-disposition') || '') : '';
      const rawBuf = await readResponseBuffer(resp);
      const preLabel = extractFilename(contentDisp, resp.url || directUrl, suggestedLabel);
      const decoded = await decodePayloadBytes(rawBuf, contentType, resp.url || directUrl, preLabel);

      return {
        content: decoded.content,
        bytes: decoded.bytes,
        arrayBuffer: decoded.bytes.buffer,
        label: decoded.label,
        finalUrl: resp.url || directUrl,
        via: 'direct',
        rewritten: !!rewritten,
        provider: provider || ''
      };
    } catch (err) {
      tDirect.clear();

      if (err instanceof RemoteFetchError) {
        throw err;
      }

      if ((err && err.name === 'AbortError') || tDirect.didTimeout()) {
        throw new RemoteFetchError(`Timed out after ${Math.round((timeoutMs || DEFAULT_TIMEOUT_MS) / 1000)}s waiting for remote server response.`, {
          kind: 'timeout',
          originalUrl,
          attemptedUrl: directUrl,
          suggestedLabel
        });
      }

      if (!isLikelyCorsOrNetworkError(err)) {
        throw new RemoteFetchError(err && err.message ? err.message : String(err), {
          kind: 'http_error',
          originalUrl,
          attemptedUrl: directUrl,
          suggestedLabel
        });
      }

      // Direct fetch blocked by CORS / network policy (TypeError)
      const blockedOrigin = safeOriginOf(directUrl);
      const targetForRelay = relayUrl || directUrl;

      if (!allowRelay) {
        throw new RemoteFetchError(
          `CORS Blocked by ${blockedOrigin}: the remote HTTPS server did not send Access-Control-Allow-Origin headers, so your browser blocked direct cross-origin read.`,
          {
            kind: 'cors_blocked',
            originalUrl,
            attemptedUrl: directUrl,
            blockedOrigin,
            suggestedLabel,
            relayTried: false
          }
        );
      }

      const relayReqUrl = buildRelayUrl(targetForRelay, customRelayUrl);
      notify(`Direct fetch blocked by ${blockedOrigin}; retrying via opt-in CORS relay...`);
      const tRelay = makeTimeoutController(timeoutMs, signal);

      try {
        const gResp = await fetchImpl(relayReqUrl, {
          method: 'GET',
          mode: 'cors',
          credentials: 'omit',
          signal: tRelay.signal
        });
        tRelay.clear();

        if (!gResp.ok) {
          let detail = `HTTP ${gResp.status} ${gResp.statusText || ''}`.trim();
          const gCt = gResp.headers && typeof gResp.headers.get === 'function' ? (gResp.headers.get('content-type') || '') : '';
          if (/json/i.test(gCt) && typeof gResp.text === 'function') {
            try {
              const errJson = JSON.parse(await gResp.text());
              if (errJson && errJson.error) detail = `${detail} (${errJson.error})`;
            } catch (_) {}
          }
          throw new RemoteFetchError(
            `CORS Blocked by ${blockedOrigin}, and opt-in relay returned ${detail}.`,
            {
              kind: 'cors_blocked',
              originalUrl,
              attemptedUrl: targetForRelay,
              blockedOrigin,
              status: gResp.status,
              suggestedLabel,
              relayTried: true,
              relayError: detail
            }
          );
        }

        const relayCt = gResp.headers && typeof gResp.headers.get === 'function' ? (gResp.headers.get('content-type') || '') : '';
        const relayCd = gResp.headers && typeof gResp.headers.get === 'function' ? (gResp.headers.get('content-disposition') || '') : '';
        const relayBuf = await readResponseBuffer(gResp);
        const preLabel = extractFilename(relayCd, targetForRelay, suggestedLabel);
        const decoded = await decodePayloadBytes(relayBuf, relayCt, targetForRelay, preLabel);

        return {
          content: decoded.content,
          bytes: decoded.bytes,
          arrayBuffer: decoded.bytes.buffer,
          label: decoded.label,
          finalUrl: targetForRelay,
          via: 'relay',
          relayUrlUsed: relayReqUrl,
          rewritten: !!rewritten,
          provider: provider || ''
        };
      } catch (rErr) {
        tRelay.clear();
        if (rErr instanceof RemoteFetchError) {
          throw rErr;
        }
        const rTimedOut = (rErr && rErr.name === 'AbortError') || tRelay.didTimeout();
        const rMsg = rTimedOut
          ? 'Opt-in CORS relay request timed out'
          : (rErr && rErr.message ? rErr.message : 'CORS relay unreachable or blocked for this app origin');
        throw new RemoteFetchError(
          `CORS Blocked by ${blockedOrigin}, and opt-in CORS relay failed (${rMsg}).`,
          {
            kind: 'cors_blocked',
            originalUrl,
            attemptedUrl: targetForRelay,
            blockedOrigin,
            suggestedLabel,
            relayTried: true,
            relayError: rMsg
          }
        );
      }
    }
  }

  async function fetchJsonDirect(fetchImpl, url, timeoutMs, signal, originalUrl, suggestedLabel, providerName) {
    const t = makeTimeoutController(timeoutMs, signal);
    try {
      const resp = await fetchImpl(url, {
        method: 'GET',
        mode: 'cors',
        credentials: 'omit',
        signal: t.signal
      });
      t.clear();
      if (!resp.ok) {
        const msg = `HTTP ${resp.status} ${resp.statusText || ''}`.trim();
        throw new RemoteFetchError(`${providerName}: ${msg}`, {
          kind: 'http_error',
          originalUrl,
          attemptedUrl: url,
          status: resp.status,
          suggestedLabel
        });
      }
      return await resp.json();
    } catch (err) {
      t.clear();
      if (err instanceof RemoteFetchError) throw err;
      if ((err && err.name === 'AbortError') || t.didTimeout()) {
        throw new RemoteFetchError(`Timed out querying ${providerName}.`, {
          kind: 'timeout',
          originalUrl,
          attemptedUrl: url,
          suggestedLabel
        });
      }
      if (isLikelyCorsOrNetworkError(err)) {
        throw new RemoteFetchError(`Network or CORS error contacting ${providerName}.`, {
          kind: 'cors_blocked',
          originalUrl,
          attemptedUrl: url,
          blockedOrigin: safeOriginOf(url),
          suggestedLabel,
          relayTried: false
        });
      }
      throw new RemoteFetchError(err && err.message ? err.message : String(err), {
        kind: 'http_error',
        originalUrl,
        attemptedUrl: url,
        suggestedLabel
      });
    }
  }

  async function resolveGitHubGist(desc, options) {
    const { fetchImpl, allowRelay, customRelayUrl, timeoutMs, signal, onStatus } = options;
    onStatus('Resolving GitHub Gist metadata via API...');
    const gist = await fetchJsonDirect(
      fetchImpl,
      desc.apiUrl,
      timeoutMs,
      signal,
      desc.originalUrl,
      desc.suggestedLabel,
      'GitHub Gist API'
    );

    const fileMap = (gist && gist.files && typeof gist.files === 'object') ? gist.files : {};
    const allFiles = Object.values(fileMap).filter(Boolean);
    if (!allFiles.length) {
      throw new RemoteFetchError('GitHub Gist contains no files.', {
        kind: 'empty_payload',
        originalUrl: desc.originalUrl,
        attemptedUrl: desc.apiUrl,
        suggestedLabel: desc.suggestedLabel
      });
    }

    let chosen = null;
    if (desc.fileSlug) {
      chosen = allFiles.find((f) => toGistFileSlug(f.filename) === desc.fileSlug) || null;
    }

    if (!chosen) {
      let candidates = allFiles.filter((f) => SEQ_FILE_EXT_RE.test(f.filename || ''));
      if (!candidates.length) {
        candidates = allFiles.filter((f) => TEXT_OR_SEQ_EXT_RE.test(f.filename || '') && !/^readme/i.test(f.filename || ''));
      }
      if (candidates.length === 1) {
        chosen = candidates[0];
      } else if (candidates.length > 1) {
        const baseGistUrl = desc.originalUrl.split('#')[0];
        throw new RemoteFetchError(
          `GitHub Gist contains ${candidates.length} sequence/data files (${candidates.map((f) => f.filename).slice(0, 6).join(', ')}). Select one below or append #file-<name> to the Gist URL.`,
          {
            kind: 'ambiguous_record',
            originalUrl: desc.originalUrl,
            attemptedUrl: desc.apiUrl,
            suggestedLabel: desc.suggestedLabel,
            candidates: candidates.map((f) => f.filename),
            candidateLinks: candidates.map((f) => ({
              label: f.filename,
              url: f.raw_url || `${baseGistUrl}#file-${toGistFileSlug(f.filename)}`
            }))
          }
        );
      } else {
        chosen = allFiles[0];
      }
    }

    const chosenLabel = sanitizeFilename(chosen.filename, desc.suggestedLabel);
    if (chosen.raw_url) {
      onStatus(`Fetching Gist raw file ${chosenLabel}...`);
      return await fetchBytesWithOptInRelay({
        fetchImpl,
        directUrl: chosen.raw_url,
        relayUrl: chosen.raw_url,
        originalUrl: desc.originalUrl,
        suggestedLabel: chosenLabel,
        rewritten: true,
        provider: desc.provider || 'GitHub Gist API',
        allowRelay,
        customRelayUrl,
        timeoutMs,
        signal,
        onStatus
      });
    }

    if (!chosen.truncated && typeof chosen.content === 'string' && chosen.content.length > 0) {
      validateFetchedText(chosen.content, chosen.type || 'text/plain', desc.apiUrl, chosenLabel);
      const bytes = new TextEncoder().encode(chosen.content);
      return {
        content: chosen.content,
        bytes,
        arrayBuffer: bytes.buffer,
        label: chosenLabel,
        finalUrl: desc.originalUrl,
        via: 'direct',
        rewritten: true,
        provider: desc.provider || 'GitHub Gist API'
      };
    }

    throw new RemoteFetchError('Selected Gist file did not expose downloadable content.', {
      kind: 'empty_payload',
      originalUrl: desc.originalUrl,
      attemptedUrl: desc.apiUrl,
      suggestedLabel: chosenLabel
    });
  }

  async function resolveZenodoRecord(desc, options) {
    const { fetchImpl, allowRelay, customRelayUrl, timeoutMs, signal, onStatus } = options;
    onStatus(`Querying Zenodo record #${desc.recordId} file index...`);
    const rec = await fetchJsonDirect(
      fetchImpl,
      desc.apiUrl,
      timeoutMs,
      signal,
      desc.originalUrl,
      desc.suggestedLabel,
      'Zenodo Record API'
    );

    const files = Array.isArray(rec && rec.files) ? rec.files.filter(Boolean) : [];
    if (!files.length) {
      throw new RemoteFetchError(`Zenodo record ${desc.recordId} contains no downloadable files.`, {
        kind: 'empty_payload',
        originalUrl: desc.originalUrl,
        attemptedUrl: desc.apiUrl,
        suggestedLabel: desc.suggestedLabel
      });
    }

    const getKey = (f) => String(f.key || f.filename || '');
    let seqCandidates = files.filter((f) => {
      const k = getKey(f);
      return SEQ_FILE_EXT_RE.test(k) && !DOC_OR_ARCHIVE_RE.test(k);
    });
    if (!seqCandidates.length) {
      seqCandidates = files.filter((f) => /\.txt$/i.test(getKey(f)) && !DOC_OR_ARCHIVE_RE.test(getKey(f)));
    }
    if (!seqCandidates.length) {
      const nonDoc = files.filter((f) => !DOC_OR_ARCHIVE_RE.test(getKey(f)));
      if (!nonDoc.length) {
        throw new RemoteFetchError(
          `Zenodo record ${desc.recordId} contains only documentation or archive files (${files.map(getKey).slice(0, 5).join(', ')}). Download and extract the archive locally, then upload it.`,
          {
            kind: 'binary_payload',
            originalUrl: desc.originalUrl,
            attemptedUrl: desc.apiUrl,
            suggestedLabel: desc.suggestedLabel
          }
        );
      }
      seqCandidates = nonDoc;
    }

    if (seqCandidates.length > 1) {
      const links = seqCandidates.map((f) => {
        const key = getKey(f);
        return {
          label: key,
          url: `https://zenodo.org/records/${desc.recordId}/files/${encodeURIComponent(key)}`
        };
      });
      throw new RemoteFetchError(
        `Zenodo record ${desc.recordId} contains ${seqCandidates.length} candidate files (${seqCandidates.map(getKey).slice(0, 6).join(', ')}). Select one below or link directly to /files/<filename>.`,
        {
          kind: 'ambiguous_record',
          originalUrl: desc.originalUrl,
          attemptedUrl: desc.apiUrl,
          suggestedLabel: desc.suggestedLabel,
          candidates: seqCandidates.map(getKey),
          candidateLinks: links
        }
      );
    }

    const chosenKey = getKey(seqCandidates[0]);
    const apiFileUrl = `https://zenodo.org/api/records/${desc.recordId}/files/${encodeURIComponent(chosenKey)}/content`;
    const chosenLabel = sanitizeFilename(pathBasename(chosenKey), desc.suggestedLabel);
    onStatus(`Fetching Zenodo file ${chosenLabel}...`);
    return await fetchBytesWithOptInRelay({
      fetchImpl,
      directUrl: apiFileUrl,
      relayUrl: apiFileUrl,
      originalUrl: desc.originalUrl,
      suggestedLabel: chosenLabel,
      rewritten: true,
      provider: desc.provider || 'Zenodo API',
      allowRelay,
      customRelayUrl,
      timeoutMs,
      signal,
      onStatus
    });
  }

  async function fetchRemoteDataset(rawInput, opts) {
    const options = opts || {};
    const fetchImpl = options.fetchImpl || (typeof fetch === 'function' ? fetch.bind(globalThis) : null);
    if (typeof fetchImpl !== 'function') {
      throw new Error('No fetch implementation available.');
    }
    const timeoutMs = typeof options.timeoutMs === 'number' ? options.timeoutMs : DEFAULT_TIMEOUT_MS;
    const onStatus = typeof options.onStatus === 'function' ? options.onStatus : function () {};
    const allowRelay = !!options.allowRelay;
    const customRelayUrl = options.customRelayUrl || '';

    const desc = normalizeAndRewriteUrl(rawInput, {
      pageProtocol: options.pageProtocol
    });

    if (desc.strategy === 'github_gist_api') {
      return await resolveGitHubGist(desc, {
        fetchImpl,
        allowRelay,
        customRelayUrl,
        timeoutMs,
        signal: options.signal,
        onStatus
      });
    }

    if (desc.strategy === 'zenodo_record_api') {
      return await resolveZenodoRecord(desc, {
        fetchImpl,
        allowRelay,
        customRelayUrl,
        timeoutMs,
        signal: options.signal,
        onStatus
      });
    }

    if (desc.rewritten) {
      onStatus(`Using ${desc.provider} CORS endpoint: ${desc.directFetchUrl}...`);
    } else if (desc.mixedContentUpgraded) {
      onStatus(`Upgrading HTTP to HTTPS for direct browser fetch: ${desc.directFetchUrl}...`);
    } else {
      onStatus(`Fetching ${desc.directFetchUrl} directly (no intermediary)...`);
    }

    return await fetchBytesWithOptInRelay({
      fetchImpl,
      directUrl: desc.directFetchUrl,
      relayUrl: desc.relayFallbackUrl,
      originalUrl: desc.originalUrl,
      suggestedLabel: desc.suggestedLabel,
      rewritten: desc.rewritten,
      provider: desc.provider,
      allowRelay,
      customRelayUrl,
      timeoutMs,
      signal: options.signal,
      onStatus
    });
  }

  return {
    DEFAULT_CORS_RELAY_URL,
    STORAGE_KEY_RELAY_OPT_IN,
    STORAGE_KEY_RELAY_CUSTOM_URL,
    RemoteFetchError,
    buildRelayUrl,
    normalizeAndRewriteUrl,
    extractFilename,
    validateFetchedText,
    decodePayloadBytes,
    isLikelyCorsOrNetworkError,
    fetchRemoteDataset
  };
});
