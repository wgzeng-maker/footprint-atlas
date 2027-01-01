async function unpack(f) {
  if (!cache.has(f)) {
    cache.set(
      f,
      (async () => {
        if (!globalThis.DecompressionStream)
          throw new Error('Use a current browser or the terminal report.');
        const input = Uint8Array.from(atob(f.cells), (c) => c.charCodeAt(0));
        const stream = new Blob([input]).stream().pipeThrough(new DecompressionStream('deflate'));
        const b = await new Response(stream).arrayBuffer();
        const m = f.ones.length;
        if (b.byteLength !== ((m * (m - 1)) / 2) * f.width * (f.missing.some(Boolean) ? 4 : 1))
          throw new Error('Unexpected count array length.');
        return new DataView(b);
      })(),
    );
  }
  return cache.get(f);
}
async function table(f, i, j) {
  const m = f.ones.length,
    x = f.ones[i],
    y = f.ones[j],
    rows = f.n;
  if (i < 0 || j >= m || i >= j) throw new Error('Select two retained positions in order.');
  const len = f.missing.some(Boolean) ? 4 : 1;
  const at = ((i * (2 * m - i - 1)) / 2 + j - i - 1) * len,
    view = await unpack(f);
  const get = (k) => view['getUint' + 8 * f.width]((at + k) * f.width, true);
  const d = get(len - 1),
    a = len === 4 ? get(0) : rows - x - y + d,
    b = len === 4 ? get(1) : y - d,
    c = len === 4 ? get(2) : x - d;
  let h = [
    a,
    b,
    c,
    d,
    rows - x - f.missing[i] - a - b,
    x - c - d,
    rows - y - f.missing[j] - a - c,
    y - b - d,
  ];
  h.push(rows - sum(h));
  if (Math.min(...h) < 0) throw new Error('Counts disagree.');
  return h;
}
