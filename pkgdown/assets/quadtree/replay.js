// Classic scripts let the local site replay the search without a web server.
(() => {
  if (typeof quadtreeData === "undefined") return;
  const { n, levels, batches, contours } = quadtreeData;
  const figure = document.getElementById("quadtree");
  const [field, map] = Array.from(figure.querySelectorAll("canvas"),
    canvas => canvas.getContext("2d"));
  if (!field || !map) return;

  const button = figure.querySelector("button");
  const slider = figure.querySelector("input");
  const counter = figure.querySelector("#sample-count");
  const stage = figure.querySelector("#search-stage");
  const reduced = window.matchMedia("(prefers-reduced-motion: reduce)");
  const size = 384;
  for (const ctx of [field, map]) ctx.scale(ctx.canvas.width / size, ctx.canvas.width / size);

  // Preserve the exact order within each vectorized call. Give small batches
  // enough screen time to see them, independently of the actual runtime.
  const samples = [];
  let elapsed = 0;
  for (const batch of batches) {
    const duration = 330 + 128 * Math.sqrt(batch.xy.length);
    batch.xy.forEach(([x, y], i) => {
      samples.push({ x: x / n, y: 1 - y / n, depth: batch.depth,
        at: elapsed + duration * (i + 1) / batch.xy.length });
    });
    elapsed += duration;
    batch.end = elapsed;
  }
  const end = Math.ceil(elapsed + 1300);
  slider.max = end;
  let time = reduced.matches ? end : 0;
  let frame;

  function dot(ctx, x, y, r, color) {
    ctx.beginPath();
    ctx.arc(x, y, r, 0, 2 * Math.PI);
    ctx.fillStyle = color;
    ctx.fill();
  }

  function lines(ctx, paths, inset, color) {
    const width = size - 2 * inset;
    ctx.lineJoin = "round";
    ctx.beginPath();
    for (const components of paths) {
      for (const path of components) {
        path.forEach(([x, y], i) => {
          const px = inset + x * width;
          const py = inset + (1 - y) * width;
          if (i === 0) ctx.moveTo(px, py);
          else ctx.lineTo(px, py);
        });
      }
    }
    ctx.strokeStyle = ctx === field ? "#0b284a99" : "#ffffff";
    ctx.lineWidth = 4;
    ctx.stroke();
    ctx.strokeStyle = color;
    ctx.lineWidth = 1.95;
    ctx.stroke();
  }

  function draw() {
    let preview;
    let call = 0;
    while (call < batches.length && batches[call].end <= time) {
      preview = batches[call].preview || preview;
      call++;
    }
    const complete = call === batches.length;
    field.clearRect(0, 0, size, size);
    if (complete) lines(field, contours, 0, "white");
    else if (preview) lines(field, preview, 0, "white");

    const pad = 7; // Keep points on all four edges visible.
    map.fillStyle = "#eff5f5";
    map.fillRect(0, 0, size, size);
    let count = 0;
    for (const sample of samples) {
      const age = time - sample.at;
      if (age < 0) break;
      count++;
      const x = pad + sample.x * (size - 2 * pad);
      const y = pad + sample.y * (size - 2 * pad);
      const r = 1.5 + (6 - sample.depth) * .42;
      const glow = Math.max(0, 1 - age / 420);
      dot(map, x, y, r + 1.3 * glow, glow ? "#d65a17" : "#245777");
      if (glow) {
        field.globalAlpha = Math.min(1, 2 * glow);
        dot(field, sample.x * size, sample.y * size, r + 1.5, "white");
        dot(field, sample.x * size, sample.y * size, r + .5, "#d65a17");
      }
    }
    field.globalAlpha = 1;
    if (complete) {
      map.globalAlpha = Math.min(1, (time - elapsed) / 950);
      lines(map, contours, pad, "#ba4512");
      map.globalAlpha = 1;
    }

    const label = { discover: "Initial grid", subdivide: "Subdivide", trace: "Trace" };
    stage.textContent = complete
      ? levels.length + " levels · " + batches.length + " calls"
      : label[batches[call].stage] + " · call " + (call + 1) + " of " + batches.length;
    counter.textContent = count.toLocaleString("en-US") + (count === 1 ? " sample" : " samples");
    slider.value = Math.round(time);
    slider.setAttribute("aria-valuetext", stage.textContent + ", " + counter.textContent);
  }

  function pause() {
    cancelAnimationFrame(frame);
    frame = null;
    button.textContent = time >= end ? "↻ Replay" : "▶ Play";
  }

  function play() {
    if (time >= end) time = 0;
    const start = performance.now() - time;
    button.textContent = "Ⅱ Pause";
    function tick(now) {
      time = Math.min(end, Math.max(0, now - start));
      draw();
      if (time < end) frame = requestAnimationFrame(tick);
      else pause();
    }
    frame = requestAnimationFrame(tick);
  }

  button.addEventListener("click", () => frame == null ? play() : pause());
  slider.addEventListener("input", () => {
    time = slider.valueAsNumber;
    pause();
    draw();
  });
  document.addEventListener("visibilitychange", () => {
    if (document.hidden) pause();
  });
  draw();
  document.getElementById("search-fallback").hidden = true;
  figure.hidden = false;
  if (reduced.matches || document.hidden) pause();
  else play();
})();
