// The R-generated script contains only recorded locations and geometry.
// Classic scripts let the examples run from a local copy of the site.
(() => {
  const root = document.querySelector(".contour-replay");
  if (!root || typeof contourData === "undefined") return;
  const { methods, n, levels, timing } = contourData;
  const compare = root.dataset.method === "compare";
  const names = {
    grid: "Grid", triangles: "Triangles", quadtree: "Quadtree", trace: "Trace",
    surface_nets: "Surface nets", dual: "Dual", project: "Project"
  };
  const stages = {
    discover: "Initial grid", grid: "Sample grid", subdivide: "Subdivide",
    bisect: "Bisect edges", trace: "Trace", refine: "Refine edges",
    normal: "Estimate normals", project: "Project"
  };
  const views = {
    1: [.5, .5], 8: [.678, .38], 24: [46.5 / n, 25.5 / n]
  };
  const params = new URLSearchParams(location.search);
  const valid = (value, fallback) => Object.hasOwn(names, value) ? value : fallback;
  const reduced = matchMedia("(prefers-reduced-motion: reduce)");
  const size = 384, sampleEnd = 10500, buildEnd = 14700, end = 16000;
  const format = new Intl.NumberFormat("en-US");
  const fraction = x => Math.max(0, Math.min(1, x));
  let zoom = Object.hasOwn(views, params.get("zoom")) ? +params.get("zoom") : 1;
  // The preset close-ups compare construction. Replay still starts at
  // the first evaluation, and swapping a method keeps the current frame.
  let time = reduced.matches ? end : zoom > 1 ? sampleEnd : 0, frame = null;
  let heat = false;
  const options = Object.entries(names).map(([key, label]) =>
    '<option value="' + key + '">' + label + '</option>').join("");
  const panels = [0, 1].map(i => {
    const title = compare
      ? '<select aria-label="' + (i ? 'Right' : 'Left') + ' method">' + options + '</select>'
      : i ? '<strong>' + names[root.dataset.method] + '</strong>'
          : '<strong>Function</strong><span class="field-key">0 <i></i> 1</span>';
    return '<div class="replay-panel"><div class="search-title">' + title +
      (compare || i ? '<span class="sample-count"></span>' : '') +
      '</div><canvas width="960" height="960" role="img"></canvas>' +
      '<div class="search-stage"></div></div>';
  });
  root.innerHTML = '<div class="search-plots">' + panels.join("") + '</div>' +
    '<div class="search-controls"><button class="play" type="button">Play</button>' +
    '<input type="range" min="0" step="10" max="' + end + '" aria-label="Replay progress">' +
    '<button class="build" type="button">Build paths</button>' +
    '<button class="finish" type="button">Result</button></div>' +
    '<div class="search-tools">' +
    (compare ? '<label>Playback <select class="mode" aria-describedby="clock-note">' +
      '<option value="samples">Equal evaluation rate</option>' +
      '<option value="sync">Synchronized</option>' +
      '<option value="runtime">Relative runtime</option></select></label>' : '') +
    '<label>Zoom <select class="zoom">' +
    '<option value="1">Full field</option><option value="8">Loop · 8×</option>' +
    '<option value="24">Bend · 24×</option></select></label>' +
    (compare ? '<label>View <select class="view"><option>Samples</option>' +
      '<option>Function</option></select></label>' : '') + '</div>' +
    (compare ? '<p id="clock-note" aria-live="polite"></p>' : '');
  const find = query => root.querySelector(query);
  if (![...root.querySelectorAll("canvas")].every(c => c.getContext("2d"))) {
    root.replaceChildren();
    return;
  }
  const playButton = find(".play"), slider = find("input"), scale = find(".zoom");
  const mode = find(".mode");
  if (compare) {
    const requested = params.get("mode");
    mode.value = ["sync", "runtime"].includes(requested) ? requested : "samples";
  }
  scale.value = zoom;

  // These are display weights, not measurements of individual batches.
  // Keep the same batch order and previews on all three clocks.
  function timeline(key) {
    const data = methods[key];
    const weights = data.batches.map(b => 2 + Math.sqrt(b.xy.length));
    const total = weights.reduce((x, y) => x + y);
    let start = 0, count = 0, preview;
    const batches = data.batches.map((batch, i) => {
      const duration = sampleEnd * weights[i] / total;
      const interval = { batch, start, duration, count, preview };
      count += batch.xy.length;
      start += duration;
      preview = batch.preview || preview;
      return interval;
    });
    return { key, data, batches, count };
  }

  function clock(track, style, maxCount, maxMs) {
    const equal = style === "samples";
    const ratio = style === "runtime" ? timing.ms[track.key] / maxMs : 1;
    const sampled = equal ? sampleEnd * track.count / maxCount : sampleEnd * ratio;
    const finished = equal ? sampled + (buildEnd - sampleEnd) : buildEnd * ratio;

    function position(t) {
      if (t <= 0) return 0;
      if (t >= sampled) return track.count;
      // One shared count avoids rounding drift between different batch sizes.
      if (equal) return Math.floor(t * maxCount / sampleEnd);
      const local = t / ratio;
      let i = track.batches.length - 1;
      while (i && track.batches[i].start > local) --i;
      const { batch, start, duration, count } = track.batches[i];
      return count + Math.floor(batch.xy.length * fraction((local - start) / duration));
    }
    return { sampled, finished, position };
  }

  function point(ctx, x, y, r) {
    ctx.moveTo(x + r, y);
    ctx.arc(x, y, r, 0, 2 * Math.PI);
  }

  function makePanel(element, index) {
    const canvas = element.querySelector("canvas");
    const ctx = canvas.getContext("2d");
    const label = element.querySelector(".search-stage");
    const counter = element.querySelector(".sample-count");
    const select = element.querySelector("select");
    const side = index ? "right" : "left";
    let track = timeline(compare ? valid(params.get(side), index ? "trace" : "quadtree")
                                 : root.dataset.method);
    let schedule;
    if (select) {
      select.value = track.key;
      select.addEventListener("change", () => {
        track = timeline(select.value);
        setClocks();
      });
    }
    ctx.scale(canvas.width / size, canvas.height / size);
    let field, width, originX, originY;
    const X = x => originX + width * x, Y = y => originY - width * y;
    const visible = (x, y) => x > -8 && x < size + 8 && y > -8 && y < size + 8;

    function setView() {
      field = compare ? heat : index === 0;
      const [cx, cy] = views[zoom];
      width = (zoom === 1 && !field ? size - 14 : size) * zoom;
      originX = size / 2 - width * cx;
      originY = size / 2 + width * cy;
      canvas.classList.toggle("heatmap", field);
      canvas.style.backgroundSize = zoom * 100 + "%";
      canvas.style.backgroundPosition = (originX / size * 100 / (1 - zoom || 1)) + "% " +
        ((originY - width) / size * 100 / (1 - zoom || 1)) + "%";
    }

    function vertices(lines, color, radius) {
      ctx.beginPath();
      for (const path of lines) {
        for (const [u, v] of path) {
          const x = X(u), y = Y(v);
          if (visible(x, y)) point(ctx, x, y, radius);
        }
      }
      ctx.fillStyle = field ? "#153d56" : "white";
      ctx.fill();
      ctx.strokeStyle = color;
      ctx.lineWidth = zoom === 1 ? 1 : 1.8;
      ctx.stroke();
    }

    function paths(lines, color, weight, progress = 1, marks = false) {
      ctx.beginPath();
      for (const path of lines) {
        const stop = (path.length - 1) * progress;
        ctx.moveTo(X(path[0][0]), Y(path[0][1]));
        for (let j = 1; j <= Math.ceil(stop); ++j) {
          const [x, y] = path[j];
          if (j <= stop) ctx.lineTo(X(x), Y(y));
          else {
            const [a, b] = path[j - 1], t = stop - j + 1;
            ctx.lineTo(X(a + (x - a) * t), Y(b + (y - b) * t));
          }
        }
      }
      ctx.lineJoin = "round";
      ctx.lineCap = "round";
      ctx.strokeStyle = field ? "#0b284a99" : "#ffffff";
      ctx.lineWidth = weight + 2;
      ctx.stroke();
      ctx.strokeStyle = color;
      ctx.lineWidth = weight;
      ctx.stroke();
      if (marks && zoom > 1) vertices(lines, color, zoom === 8 ? 3 : 4);
    }

    // This lattice is a scale guide. A line on it does not imply that
    // the sampler visited every corner of the square.
    function lattice() {
      const [cx, cy] = views[zoom];
      const radius = .5 / zoom;
      ctx.beginPath();
      for (let i = Math.floor((cx - radius) * n); i <= (cx + radius) * n; ++i) {
        for (let j = Math.floor((cy - radius) * n); j <= (cy + radius) * n; ++j) {
          const a = X(i / n), b = Y(j / n), w = width / n;
          ctx.moveTo(a, b - w);
          ctx.lineTo(a, b);
          ctx.lineTo(a + w, b);
          if (track.key === "triangles") {
            const flip = (i + j) % 2;
            ctx.moveTo(a, b - flip * w);
            ctx.lineTo(a + w, b - (1 - flip) * w);
          }
        }
      }
      ctx.lineWidth = zoom === 1 ? .5 : 1;
      ctx.strokeStyle = field ? "#ffffff66" : "#63898e65";
      ctx.stroke();
    }

    function samples(active, done) {
      // Draw each batch in one pass. Recent points flash on both panels.
      const old = new Path2D(), hot = new Path2D();
      const earlier = schedule.position(time - 330);
      for (const { batch, count } of track.batches) {
        if (count >= done) break;
        const len = batch.xy.length;
        const last = Math.min(len, done - count);
        const first = Math.max(0, earlier - count);
        const radius = batch.depth == null ? (batch.stage === "grid" ? 1.4 : 1.1) :
          1.5 + (6 - batch.depth) * .42;
        for (let i = field ? first : 0; i < last; ++i) {
          const x = X(batch.xy[i][0]), y = Y(batch.xy[i][1]);
          if (!visible(x, y)) continue;
          const recent = i >= first;
          point(recent ? hot : old, x, y, radius * (zoom > 1 ? 1.55 : 1) + (recent ? 1 : 0));
        }
      }
      if (!field) {
        ctx.fillStyle = active ? "#245777" : "#245777a6";
        ctx.fill(old);
      } else {
        ctx.strokeStyle = "white";
        ctx.lineWidth = 2;
        ctx.stroke(hot);
      }
      ctx.fillStyle = "#db5511";
      ctx.fill(hot);
    }

    function tangents(normals) {
      const arm = .78 * width / n;
      ctx.beginPath();
      for (const [x, y, u, v] of normals) {
        ctx.moveTo(X(x) - v * arm, Y(y) - u * arm);
        ctx.lineTo(X(x) + v * arm, Y(y) + u * arm);
      }
      ctx.lineWidth = 1.65;
      ctx.strokeStyle = field ? "#153d56" : "#078071";
      ctx.stroke();
    }

    // The five closed components of this example retain their chord
    // order through both projection rounds. Show the correction from
    // each old midpoint to the added vertex in the next R result.
    function corrections(before, after) {
      ctx.beginPath();
      before.forEach((path, k) => {
        for (let j = 1; j < path.length; ++j) {
          const [x, y] = after[k][2 * j - 1];
          if (!visible(X(x), Y(y))) continue;
          ctx.moveTo(X((path[j][0] + path[j-1][0]) / 2), Y((path[j][1] + path[j-1][1]) / 2));
          ctx.lineTo(X(x), Y(y));
        }
      });
      ctx.lineWidth = 2;
      ctx.strokeStyle = field ? "#153d56" : "#078071";
      ctx.stroke();
    }

    function construction(p) {
      const { key, data: { steps, contours, normals } } = track;
      const color = field ? "white" : "#ba4512";
      const guide = field ? "#143855" : "#087d75";
      const weight = zoom === 1 ? 1.95 : 2.5;
      if (p >= 1) {
        paths(contours, color, weight, 1, true);
        return "Complete";
      }
      if (!steps.length) {
        // Draw each chord from the first crossing to the second, so
        // every square (or triangle) in a close-up builds simultaneously.
        const t = fraction((p - .18) / .72);
        const segments = [];
        for (const path of contours) {
          for (let j = 1; j < path.length; ++j) segments.push([path[j - 1], path[j]]);
        }
        if (t > 0) paths(segments, color, weight, t);
        if (zoom > 1 || t < 1) vertices(contours, color, zoom === 1 ? 1.5 : 3.5);
        if (!t) return "Edge crossings";
        return key === "triangles" ? "Join across triangles" : "Join across squares";
      }
      const chords = steps[0].paths;
      if (p < .25) {
        paths(chords, guide, weight, 1, true);
        return steps[0].label;
      }
      if (key === "project") {
        const first = p < .62;
        const before = first ? chords : steps[1].paths;
        const after = first ? steps[1].paths : contours;
        if (zoom > 1) {
          paths(before, guide, 1.35);
          corrections(before, after);
        }
        paths(after, color, weight, 1, true);
        return first ? steps[1].label : "Second projection";
      }
      if (p < .62) {
        paths(chords, guide, 1.5, 1, true);
        if (normals && zoom > 1) tangents(normals);
        vertices(contours, field ? "#ffcf63" : color, zoom === 1 ? 1.8 : 4);
        return normals ? "Fit tangents" : "Cell midpoints";
      }
      if (zoom > 1 && normals) tangents(normals);
      paths(contours, color, weight, 1, true);
      return normals ? "Join fitted vertices" : "Join midpoints";
    }

    function draw() {
      const { key, batches } = track;
      const { sampled, finished, position } = schedule;
      const sampling = time < sampled;
      const done = position(time);
      ctx.clearRect(0, 0, size, size);
      if (!sampling && (zoom > 1 || key === "triangles" && time < finished)) lattice();
      let stage, calls = batches.length;
      if (sampling) {
        let i = batches.length - 1;
        while (i && batches[i].count > done) --i;
        const { batch, preview } = batches[i];
        calls = i + 1;
        stage = stages[batch.stage] + " · call " + calls + " of " + batches.length;
        if (preview && (field || compare)) paths(preview, field ? "white" : "#ba4512", 1.8);
      }
      samples(sampling, done);
      if (!sampling) {
        stage = construction((time - sampled) / (finished - sampled));
        stage += " · " + calls + (calls === 1 ? " call" : " calls");
      }
      const text = format.format(done) + (done === 1 ? " sample" : " samples");
      if (counter) counter.textContent = text;
      label.textContent = counter ? stage : "Levels " + levels.join(", ");
      const summary = names[key] + ", " + text + ", " + stage;
      canvas.setAttribute("aria-label", (field ? "Function" : "Sample locations") + ", " + summary);
      return summary;
    }
    return {
      setView, draw,
      get track() { return track; },
      setClock(style, maxCount, maxMs) { schedule = clock(track, style, maxCount, maxMs); }
    };
  }

  const plots = Array.from(root.querySelectorAll(".replay-panel"), makePanel);
  function setClocks() {
    const style = compare ? mode.value : "sync";
    const maxCount = Math.max(...plots.map(p => p.track.count));
    const maxMs = style === "runtime" ? Math.max(...plots.map(p => timing.ms[p.track.key])) : 0;
    plots.forEach(plot => plot.setClock(style, maxCount, maxMs));
    if (compare) {
      let note;
      if (style === "samples") {
        const rate = (1000 * maxCount / sampleEnd).toFixed(1);
        note = "Both show " + rate + " samples per second. Each then takes 4.2 seconds to build paths.";
      } else if (style === "runtime") {
        const times = plots.map(p => timing.ms[p.track.key]);
        const labels = plots.map(p => names[p.track.key]);
        const summary = labels.map((label, i) => label + " " + times[i].toFixed(3) + " ms");
        const ratio = (maxMs / Math.min(...times)).toFixed(2);
        note = times[0] === times[1] ? "Both use the same median of " + maxMs.toFixed(3) + " ms." :
          summary.join(" · ") + ". " + labels[times.indexOf(maxMs)] + " took " + ratio + "× as long.";
        note += " Only the total was timed.";
      } else {
        note = "Both sample for 10.5 seconds, then build paths together. Small batches get extra time.";
      }
      find("#clock-note").textContent = note;
    }
    draw();
  }
  function draw() {
    const summaries = plots.map(plot => plot.draw());
    slider.value = time;
    slider.setAttribute("aria-valuetext", compare ? summaries.join(". ") : summaries[0]);
  }
  function setView() {
    zoom = +scale.value;
    heat = compare && find(".view").selectedIndex === 1;
    plots.forEach(plot => plot.setView());
    draw();
  }
  function pause() {
    cancelAnimationFrame(frame);
    frame = null;
    playButton.textContent = time >= end ? "↻ Replay" : "▶ Play";
  }
  function seek(t) {
    time = t;
    pause();
    draw();
  }
  function play() {
    if (time >= end) time = 0;
    const start = performance.now() - time;
    playButton.textContent = "Ⅱ Pause";
    function tick(now) {
      time = Math.min(end, Math.max(0, now - start));
      draw();
      if (time < end) frame = requestAnimationFrame(tick);
      else pause();
    }
    frame = requestAnimationFrame(tick);
  }
  playButton.addEventListener("click", () => frame == null ? play() : pause());
  find(".build").addEventListener("click", () => {
    seek(sampleEnd);
    if (!reduced.matches) play();
  });
  find(".finish").addEventListener("click", () => seek(end));
  slider.addEventListener("input", () => seek(slider.valueAsNumber));
  scale.addEventListener("change", setView);
  if (compare) {
    find(".view").addEventListener("change", setView);
    mode.addEventListener("change", () => {
      setClocks();
      if (time >= end && !reduced.matches) play();
    });
  }
  document.addEventListener("visibilitychange", () => {
    if (document.hidden) pause();
  });
  reduced.addEventListener("change", () => { if (reduced.matches) seek(end); });
  plots.forEach(plot => plot.setView());
  setClocks();
  const fallback = document.getElementById(root.dataset.fallback);
  if (fallback) fallback.hidden = true;
  if (reduced.matches || document.hidden) pause();
  else play();
})();
