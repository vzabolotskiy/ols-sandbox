// ===================== Modules =====================
(() => {
const L = Lib, $ = id => document.getElementById(id), num = id => { const e = $(id); return e.dataset.vals ? +e.dataset.vals.split(",")[+e.value] : +e.value; };
const { f, fp, sgn, pct, css } = L;
const pS = v => (isFinite(v) ? v : 1).toFixed(4);   // Stata-style p-values in the Stata panels
const verdict = rej => `<span class="verdict ${rej ? "rej" : "acc"}">${rej ? "Reject H₀" : "Fail to reject H₀"}</span>`;
const stat = (k, v) => `<div><span class="k">${k}</span><span class="v">${v}</span></div>`;
const visible = cv => cv && cv.clientWidth > 0;
const modules = {};

// wire a module: inputs re-render; "new sample" reseeds; MC button runs simulation
function wire(key, mod, inputs, pre) {
  if (!inputs.every(id => $(id))) { console.warn("OLS Sandbox: markup for tab \"" + key + "\" is missing; skipping it"); return; }
  modules[key] = mod;
  inputs.forEach(id => {
    const el = $(id), go = () => { mod.mc = null; mod.render(); };
    el.addEventListener(el.tagName === "SELECT" || el.type === "checkbox" || el.type === "radio" ? "change" : "input", go);   // "change" is reliable for these in every browser
  });
  const nb = $(pre + "-new"); if (nb) nb.addEventListener("click", () => { mod.seed = L.nextSeed(mod.seed); mod.Z = null; mod.mc = null; mod.render(); });
  const mb = $(pre + "-mc"); if (mb) mb.addEventListener("click", () => { mb.disabled = true; setTimeout(() => { mod.runMC(); mb.disabled = false; mod.draw(); }, 10); });
}
const getZ = (mod, m) => mod.Z || (mod.Z = L.normals(mod.seed, L.MAXN, m));

// =====================================================================
// 1. Multiple regression & OVB
// =====================================================================
const ovb = {
  seed: 20261014, Z: null, mc: null, last: null,
  P() { return { b1: num("o-b1"), b2: num("o-b2"), rho: num("o-rho"), sig: num("o-sig"), n: num("o-n"), x3: $("o-x3").checked }; },
  data(Z, p, n) {
    const s = Math.sqrt(1 - p.rho * p.rho), x1 = new Float64Array(n), x2 = new Float64Array(n), x3 = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      x1[i] = 10 + 2 * Z[0][i]; x2[i] = 20 + 3 * (p.rho * Z[0][i] + s * Z[1][i]); x3[i] = 50 + 10 * Z[2][i];
      y[i] = 100 + p.b1 * x1[i] + p.b2 * x2[i] + p.sig * Z[3][i];
    }
    return { x1, x2, x3, y };
  },
  render() {
    const p = this.P();
    $("o-b1o").textContent = f(p.b1, 1); $("o-b2o").textContent = f(p.b2, 1); $("o-rhoo").textContent = f(p.rho, 2); $("o-sigo").textContent = f(p.sig, 1);
    $("o-dgp").innerHTML = `True model: y = 100 <b>${sgn(p.b1)}</b>·x₁ <b>${sgn(p.b2)}</b>·x₂ + u &nbsp;·&nbsp; x₁ ~ N(10, 2²), x₂ ~ N(20, 3²) &nbsp;·&nbsp; corr(x₁, x₂) = <b>${f(p.rho, 2)}</b> &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b> &nbsp;·&nbsp; n = <b>${p.n}</b>`;
    const d = this.data(getZ(this, 4), p, p.n);
    const S = L.ols([d.x1], d.y), Lg = L.ols([d.x1, d.x2], d.y), L3 = p.x3 ? L.ols([d.x1, d.x2, d.x3], d.y) : null;
    const delta = L.ols([d.x1], d.x2).b[1];
    const vif = 1 / (1 - L.ols([d.x2], d.x1).r2), vif3 = p.x3 ? 1 / (1 - L.ols([d.x2, d.x3], d.x1).r2) : NaN;
    this.last = { p, d, S, Lg, L3, delta, vif, vif3 };
    // table
    const models = [{ title: "Short: y on x₁", cls: "c-short", R: S, names: ["x1"], vif: 1 }, { title: "Long: y on x₁, x₂", cls: "c-long", R: Lg, names: ["x1", "x2"], vif }];
    if (L3) models.push({ title: "Long + x₃", cls: "c-long", R: L3, names: ["x1", "x2", "x3"], vif: vif3 });
    $("o-tab").innerHTML = L.regTable(models, [["x1", "x₁"], ["x2", "x₂"], ["x3", "x₃"], ["_cons", "constant"]], [
      ["R²", m => f(m.R.r2, 4)], ["Adjusted R²", m => f(m.R.adj, 4)], ["Root MSE (σ̂)", m => f(m.R.rmse, 3)], ["SSR", m => f(m.R.ssr, 1)],
      ["Overall F (p)", m => `${f(m.R.F, 2)} (${fp(m.R.pF)})`], ["df residual", m => m.R.df], ["VIF for x₁", m => f(m.vif, 2)]]);
    // notes
    const out = [];
    out.push(`Adding x₂ moved β̂₁ from <code>${f(S.b[1])}</code> to <code>${f(Lg.b[1])}</code>. The true value is <code>${f(p.b1, 1)}</code>.` +
      (Math.abs(p.rho) < 0.05 ? " x₁ and x₂ are (almost) uncorrelated, so leaving x₂ out barely biases β̂₁."
        : Math.sign(S.b[1]) !== Math.sign(Lg.b[1]) && Math.abs(S.b[1]) > 0.05 ? " The sign flipped: the short regression gets even the direction wrong." : ""));
    out.push(`se(β̂₁) went from <code>${f(S.se[1])}</code> to <code>${f(Lg.se[1])}</code> (×${(Lg.se[1] / S.se[1]).toFixed(2)}). Two forces pull in opposite directions: σ̂ falls from <code>${f(S.rmse, 2)}</code> to <code>${f(Lg.rmse, 2)}</code> because x₂ leaves the error, but the VIF of <code>${f(vif, 2)}</code> inflates the variance because x₁ and x₂ move together.`);
    const Fq = (S.ssr - Lg.ssr) / (Lg.ssr / Lg.df);
    out.push(`R² rose from <code>${f(S.r2, 3)}</code> to <code>${f(Lg.r2, 3)}</code>. F-test for adding x₂: F = (SSR<sub>R</sub> − SSR<sub>U</sub>)/1 ÷ SSR<sub>U</sub>/${Lg.df} = <code>${f(Fq, 2)}</code>, which equals t² = <code>${f(Lg.t[2] ** 2, 2)}</code>.`);
    if (L3) {
      const t3 = Math.abs(L3.t[3]);
      out.push(`x₃ is pure noise. Its |t| = <code>${f(t3, 2)}</code>, so adjusted R² ${L3.adj > Lg.adj ? "rose" : "fell"} (<code>${f(Lg.adj, 4)}</code> → <code>${f(L3.adj, 4)}</code>) while plain R² still rose. Adjusted R² goes up exactly when the added variable has |t| &gt; 1.` +
        (L3.p[3] < 0.05 ? " It is “significant” at 5% in this sample: that happens 1 time in 20 by chance." : ""));
    }
    $("o-notes").innerHTML = out.map(s => `<li>${s}</li>`).join("");
    $("o-ovb").innerHTML = `Omitted variable bias, exact in-sample:<br>
      <span class="s">β̃₁</span> = <span class="l">β̂₁</span> + <span class="l">β̂₂</span> · δ̃₁<br>
      <span class="s">${f(S.b[1])}</span> = <span class="l">${f(Lg.b[1])}</span> + <span class="l">${f(Lg.b[2])}</span> · ${f(delta)} &nbsp;(bias = ${f(Lg.b[2] * delta)})<br>
      <span class="m">δ̃₁ = slope from regressing x₂ on x₁ in this sample.</span><br><br>
      <b>In the population</b> (what the short regression is centred on across samples):<br>
      In this example x₁ ~ N(10, 2²) and x₂ ~ N(20, 3²), so SD₁ = 2 and SD₂ = 3.<br>
      δ₁ = Cov(x₁, x₂) / Var(x₁) = (corr · SD₁ · SD₂) / SD₁² = (${f(p.rho, 2)} × 2 × 3) / 2² = <span class="l">${f(1.5 * p.rho, 3)}</span><br>
      bias = β₂ · δ₁ = ${f(p.b2, 1)} × ${f(1.5 * p.rho, 3)} = <span class="s">${f(p.b2 * 1.5 * p.rho, 3)}</span> &nbsp;<span class="m">(${Math.abs(p.b2 * p.rho) < 1e-9 ? "no bias" : (p.b2 * p.rho > 0 ? "upward: sign(β₂) = sign(corr)" : "downward: sign(β₂) ≠ sign(corr)")})</span><br>
      E[β̃₁] = β₁ + β₂ · δ₁ = ${f(p.b1, 1)} + ${f(p.b2 * 1.5 * p.rho, 3)} = <span class="s">${f(p.b1 + p.b2 * 1.5 * p.rho, 3)}</span> &nbsp;<span class="m">vs. ${f(S.b[1], 3)} in this sample</span>`;
    $("o-stata").textContent = [". regress y x1                   // short regression", "", L.stataOut(S, "y", ["x1"]), "",
      ". regress y x1 x2                // long regression", "", L.stataOut(Lg, "y", ["x1", "x2"]), "",
      `. regress x2 x1                  // slope = δ̃₁ = ${f(delta, 4)}`,
      `.                                // check: ${f(Lg.b[1], 4)} + ${f(Lg.b[2], 4)} × ${f(delta, 4)} = ${f(S.b[1], 4)}`,
      ". avplot x1                      // the partialled-out plot"].join("\n");
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("o-cvRaw"))) return;
    const { d, p, S, Lg, L3 } = this.last;
    // raw scatter
    let P = L.chart($("o-cvRaw"), L.range([d.x1]), L.range([d.y]), { xlab: "x₁", ylab: "y" });
    const [lo2, hi2] = L.range([d.x2], 0), clo = css("--seq-lo"), chi = css("--seq-hi");
    L.dots(P, d.x1, d.y, i => L.mix(clo, chi, (d.x2[i] - lo2) / (hi2 - lo2 || 1)), { alpha: 0.85 });
    const m1 = L.mean(d.x1), my = L.mean(d.y);
    L.curve(P, x => S.b[0] + S.b[1] * x, css("--short"), { N: 2 });
    L.curve(P, x => my + Lg.b[1] * (x - m1), css("--long"), { N: 2, dash: [7, 5] });
    // added-variable plot
    const others = p.x3 ? [d.x2, d.x3] : [d.x2];
    const rx = L.ols(others, d.x1).res, ry = L.ols(others, d.y).res, B = (L3 || Lg).b[1];
    P = L.chart($("o-cvAV"), L.range([rx]), L.range([ry]), { xlab: "x₁ residualized on " + (p.x3 ? "x₂, x₃" : "x₂"), ylab: "y residualized" });
    L.dots(P, rx, ry, css("--dot"), { alpha: 0.6 });
    L.curve(P, x => B * x, css("--long"), { N: 2 });
    // MC
    const cv = $("o-cvMC");
    if (!this.mc) { L.message(cv, "Press “Run 500 samples” to see how the short and long estimators behave across samples."); $("o-mcstats").innerHTML = ""; return; }
    const mc = this.mc, pred = mc.p.b1 + mc.p.b2 * 1.5 * mc.p.rho;
    const xr = L.range([mc.sh, mc.lg], 0.05, [mc.p.b1, pred]), bins = 40;
    const ymax = Math.max(L.histMax(mc.sh, xr[0], xr[1], bins), L.histMax(mc.lg, xr[0], xr[1], bins)) * 1.12;
    P = L.chart(cv, xr, [0, ymax], { xlab: "estimate of β₁", ylab: "count" });
    L.hist(P, mc.sh, bins, css("--short")); L.hist(P, mc.lg, bins, css("--long"));
    L.vline(P, mc.p.b1, css("--ink"), { label: "true β₁" });
    L.vline(P, pred, css("--short"), { dash: [4, 4], label: "OVB prediction", row: 1 });
    $("o-mcstats").innerHTML = stat("mean short β̃₁", f(L.mean(mc.sh))) + stat("OVB prediction β₁ + β₂·δ₁ (dashed)", f(pred)) +
      stat("mean long β̂₁", f(L.mean(mc.lg))) + stat("SD of long β̂₁ across samples", f(L.sd(mc.lg))) +
      stat("average reported se(β̂₁)", f(L.mean(mc.se))) + stat("95% CIs containing true β₁", pct(mc.cover));
  },
  runMC() {
    const p = this.P(), R = 500, sh = [], lg = [], se = []; let cover = 0, tc = null;
    for (let r = 0; r < R; r++) {
      const d = this.data(L.normals(this.seed + 1000 + r, p.n, 4), p, p.n);
      const S = L.ols([d.x1], d.y), Lg = L.ols([d.x1, d.x2], d.y);
      if (tc === null) tc = L.tcrit(Lg.df, 0.05);
      sh.push(S.b[1]); lg.push(Lg.b[1]); se.push(Lg.se[1]);
      if (Math.abs(Lg.b[1] - p.b1) <= tc * Lg.se[1]) cover++;
    }
    this.mc = { p, sh, lg, se, cover: cover / R };
  }
};
wire("ovb", ovb, ["o-b1", "o-b2", "o-rho", "o-sig", "o-n", "o-x3"], "o");

// =====================================================================
// 2. Multicollinearity & VIF
// =====================================================================
const vif = {
  seed: 31415, Z: null, mc: null, last: null,
  P() { return { rho: num("v-rho"), sig: num("v-sig"), n: num("v-n"), perf: $("v-perf").checked }; },
  data(Z, p, n, rho = p.rho) {
    const s = Math.sqrt(Math.max(0, 1 - rho * rho)), x1 = new Float64Array(n), x2 = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      x1[i] = 10 + 2 * Z[0][i];
      x2[i] = p.perf ? 5 + 1.5 * x1[i] : 20 + 3 * (rho * Z[0][i] + s * Z[1][i]);
      y[i] = 100 - x1[i] + 2 * x2[i] + p.sig * Z[2][i];
    }
    return { x1, x2, y };
  },
  render() {
    const p = this.P();
    $("v-rhoo").textContent = p.perf ? "1 (exact)" : f(p.rho, 3); $("v-sigo").textContent = f(p.sig, 1);
    $("v-rho").disabled = p.perf;
    $("v-dgp").innerHTML = `True model: y = 100 <b>− 1.0</b>·x₁ <b>+ 2.0</b>·x₂ + u &nbsp;·&nbsp; corr(x₁, x₂) = <b>${p.perf ? "1 (x₂ = 5 + 1.5·x₁)" : f(p.rho, 3)}</b> &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b> &nbsp;·&nbsp; n = <b>${p.n}</b> &nbsp;·&nbsp; population VIF = 1/(1 − corr²) = <b>${p.perf ? "∞" : f(1 / (1 - p.rho ** 2), 2)}</b>`;
    const d = this.data(getZ(this, 3), p, p.n);
    const R = L.ols([d.x1, d.x2], d.y);
    const r1 = p.perf ? 1 : L.ols([d.x2], d.x1).r2, VIF = 1 / (1 - r1), SST1 = L.sst(d.x1);
    this.last = { p, d, R, r1, VIF, SST1 };
    if (!R) {   // perfect collinearity
      const S = L.ols([d.x1], d.y);
      $("v-tab").innerHTML = `<caption style="caption-side:top;text-align:left;font-family:var(--f-mono);font-size:13px;color:var(--reject);padding-bottom:8px">note: x2 omitted because of collinearity</caption>` +
        L.regTable([{ title: "regress y x1 x2", cls: "c-long", R: S, names: ["x1"] }], [["x1", "x₁"], ["_cons", "constant"]], [["R²", m => f(m.R.r2, 4)], ["Root MSE", m => f(m.R.rmse, 3)]]);
      $("v-ftest").innerHTML = `<span class="r">X′X cannot be inverted.</span> Any change in x₁ comes with an exact change in x₂, so the data cannot separate β₁ from β₂.<br>
        <span class="m">What Stata reports for x₁ (${f(S.b[1])}) is β₁ + 1.5·β₂ = −1 + 3 = 2: the combined effect, not β₁.</span>`;
      $("v-formula").innerHTML = `r₁² = 1 &nbsp;⇒&nbsp; VIF = 1/(1 − 1) = <span class="r">∞</span><br><span class="m">The no-perfect-multicollinearity assumption fails.</span>`;
    } else {
      const se0 = R.rmse / Math.sqrt(SST1);
      $("v-formula").innerHTML = `se(β̂₁) = σ̂ / √[SST₁ (1 − r₁²)]<br>
        &nbsp; = ${f(R.rmse, 3)} / √[${f(SST1, 1)} × (1 − ${f(r1, 4)})] = <span class="l">${f(R.se[1], 4)}</span><br>
        &nbsp; = ${f(se0, 4)} × √VIF = ${f(se0, 4)} × √${f(VIF, 2)}`;
      const mx = Math.max(se0, R.se[1]) * 1.08;
      $("v-bars").innerHTML = [["if x₁ ⟂ x₂ (VIF = 1)", se0, "var(--muted)"], ["actual (VIF = " + f(VIF, 1) + ")", R.se[1], "var(--long)"]].map(([k, v, c]) =>
        `<div class="bar"><span>${k}</span><span class="track"><span class="fill" style="width:${(100 * v / mx).toFixed(1)}%;background:${c}"></span></span><span class="num">${f(v, 3)}</span></div>`).join("");
      $("v-tab").innerHTML = L.regTable([{ title: "regress y x1 x2", cls: "c-long", R, names: ["x1", "x2"] }], [["x1", "x₁"], ["x2", "x₂"], ["_cons", "constant"]], [
        ["R²", m => f(m.R.r2, 4)], ["Root MSE (σ̂)", m => f(m.R.rmse, 3)], ["r₁² (x₁ on x₂)", () => f(r1, 4)], ["VIF (same for x₁ and x₂)", () => f(VIF, 2)]]);
      const Fr = R.pF < 0.05, t1 = R.p[1] < 0.05, t2 = R.p[2] < 0.05;
      $("v-ftest").innerHTML = `Individual: t₁ = ${f(R.t[1], 2)} (p = ${fp(R.p[1])}) ${verdict(t1)} &nbsp; t₂ = ${f(R.t[2], 2)} (p = ${fp(R.p[2])}) ${verdict(t2)}<br>
        Joint H₀: β₁ = β₂ = 0: F(2, ${R.df}) = ${f(R.F, 2)} (p = ${fp(R.pF)}) ${verdict(Fr)}` +
        (!t1 && !t2 && Fr ? `<br><span class="l">Neither slope is significant alone, but together they clearly matter: the data cannot tell which one does the work.</span>` : "");
    }
    if (p.perf) $("v-bars").innerHTML = "";
    if (R) $("v-stata").textContent = [". regress y x1 x2", "", L.stataOut(R, "y", ["x1", "x2"]), "",
      `. estat vif                      // VIF = ${f(VIF, 2)} for both x1 and x2 (1/VIF = ${f(1 / VIF, 4)})`,
      `. regress x1 x2                  // R-squared = r₁² = ${f(r1, 4)}`,
      `. test x1 x2                     // F(2, ${R.df}) = ${f(R.F, 2)}, Prob > F = ${pS(R.pF)}`].join("\n");
    else $("v-stata").textContent = [". regress y x1 x2", "note: x2 omitted because of collinearity.", "",
      L.stataOut(L.ols([d.x1], d.y), "y", ["x1"]), "", "// Stata drops x2: the data cannot separate β₁ from β₂."].join("\n");
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("v-cvX"))) return;
    const { d, VIF, p } = this.last;
    let P = L.chart($("v-cvX"), L.range([d.x1]), L.range([d.x2]), { xlab: "x₁", ylab: "x₂" });
    L.dots(P, d.x1, d.x2, css("--dot"), { alpha: 0.6 });
    L.label(P, `r₁² = ${p.perf ? "1" : f(this.last.r1, 3)}   VIF = ${p.perf ? "∞" : f(VIF, 2)}`, P.m.l + 4, P.m.t + 4, css("--ink"));
    // VIF gauge (log scale)
    const lmax = Math.log10(200), v = Math.min(lmax, Math.log10(Math.max(1, VIF)));
    P = L.chart($("v-cvGauge"), [0, lmax], [0, 1], { noY: true, xticks: [1, 2, 5, 10, 20, 50, 100, 200].map(Math.log10), xfmt: x => String(Math.round(10 ** x)), xlab: "VIF (log scale)" });
    const { ctx } = P;
    ctx.fillStyle = L.alpha(css("--reject"), 0.14); ctx.fillRect(P.X(1), P.m.t, P.X(lmax) - P.X(1), P.h - P.m.t - P.m.b);
    L.label(P, "VIF ≥ 10: multicollinearity problem", P.X(1), P.m.t + 2, css("--reject"));
    ctx.fillStyle = css("--long"); ctx.fillRect(P.X(0), P.Y(0.62), P.X(v) - P.X(0), P.Y(0.22) - P.Y(0.62));
    L.vline(P, v, css("--ink"), { width: 2.5 });
    // MC
    const cv = $("v-cvMC");
    if (!this.mc) { L.message(cv, p.perf ? "With perfect collinearity there is nothing to simulate: OLS cannot be computed." : "Press “Run 500 samples” to draw 500 samples at this correlation and 500 at zero correlation."); $("v-mcstats").innerHTML = ""; return; }
    const mc = this.mc;
    const xr = L.range([mc.b1, mc.b1z], 0.05, [-1]), yr = L.range([mc.b2, mc.b2z], 0.05, [2]);
    P = L.chart(cv, xr, yr, { xlab: "β̂₁", ylab: "β̂₂" });
    L.dots(P, mc.b1z, mc.b2z, css("--muted"), { alpha: 0.35, r: 2 });
    L.dots(P, mc.b1, mc.b2, css("--long"), { alpha: 0.55, r: 2 });
    L.vline(P, -1, css("--ink"), { width: 1.5, dash: [4, 4] });
    P.ctx.save(); P.ctx.strokeStyle = css("--ink"); P.ctx.setLineDash([4, 4]); P.ctx.lineWidth = 1.5; P.ctx.beginPath(); P.ctx.moveTo(P.m.l, P.Y(2)); P.ctx.lineTo(P.w - P.m.r, P.Y(2)); P.ctx.stroke(); P.ctx.restore();
    $("v-mcstats").innerHTML = stat("SD of β̂₁ at this corr", f(L.sd(mc.b1), 4)) + stat("SD of β̂₁ at corr = 0", f(L.sd(mc.b1z), 4)) +
      stat("ratio (≈ √VIF = " + f(Math.sqrt(1 / (1 - mc.p.rho ** 2)), 2) + ")", f(L.sd(mc.b1) / L.sd(mc.b1z), 2)) +
      stat("mean β̂₁ (true −1)", f(L.mean(mc.b1))) + stat("corr(β̂₁, β̂₂) across samples", f(L.corr(mc.b1, mc.b2), 2)) +
      stat("samples with t₁ significant", pct(mc.s1)) + stat("samples with t₂ significant", pct(mc.s2)) +
      stat("samples where joint F rejects", pct(mc.sF)) + stat("F rejects, both t insignificant", pct(mc.sBoth));
  },
  runMC() {
    const p = this.P(); if (p.perf) { this.mc = null; return; }
    const R = 500, b1 = [], b2 = [], b1z = [], b2z = []; let s1 = 0, s2 = 0, sF = 0, sB = 0;
    for (let r = 0; r < R; r++) {
      const Z = L.normals(this.seed + 2000 + r, p.n, 3);
      const d = this.data(Z, p, p.n), E = L.ols([d.x1, d.x2], d.y);
      const dz = this.data(Z, p, p.n, 0), Ez = L.ols([dz.x1, dz.x2], dz.y);
      b1.push(E.b[1]); b2.push(E.b[2]); b1z.push(Ez.b[1]); b2z.push(Ez.b[2]);
      const a = E.p[1] < 0.05, b = E.p[2] < 0.05, c = E.pF < 0.05;
      s1 += a; s2 += b; sF += c; sB += (!a && !b && c);
    }
    this.mc = { p, b1, b2, b1z, b2z, s1: s1 / R, s2: s2 / R, sF: sF / R, sBoth: sB / R };
  }
};
wire("vif", vif, ["v-rho", "v-sig", "v-n", "v-perf"], "v");

// =====================================================================
// 3. Inference: t-tests and confidence intervals
// =====================================================================
const inf = {
  seed: 27182, Z: null, mc: null, last: null,
  P() { return { b1: num("i-b1"), c: num("i-c"), a: num("i-a"), sig: num("i-sig"), n: num("i-n"), rho: num("i-rho") }; },
  data(Z, p, n) {
    const s = Math.sqrt(1 - p.rho * p.rho), x1 = new Float64Array(n), x2 = new Float64Array(n), x3 = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      x1[i] = 10 + 2 * Z[0][i]; x2[i] = 20 + 3 * (p.rho * Z[0][i] + s * Z[1][i]); x3[i] = 50 + 10 * Z[2][i];
      y[i] = 100 + p.b1 * x1[i] + 0.4 * x2[i] + 0.1 * x3[i] + p.sig * Z[3][i];
    }
    return { x1, x2, x3, y };
  },
  stats(d, p) {
    const U = L.ols([d.x1, d.x2, d.x3], d.y);
    const t = (U.b[1] - p.c) / U.se[1];
    return { U, t, pt: L.pT(t, U.df) };
  },
  render() {
    const p = this.P();
    $("i-b1o").textContent = f(p.b1, 1); $("i-co").textContent = f(p.c, 1); $("i-sigo").textContent = f(p.sig, 1);
    $("i-dgp").innerHTML = `True model: y = 100 <b>${sgn(p.b1)}</b>·x₁ + 0.40·x₂ + 0.10·x₃ + u &nbsp;·&nbsp; x₁ ~ N(10, 2²), x₂ ~ N(20, 3²), x₃ ~ N(50, 10²) &nbsp;·&nbsp; corr(x₁, x₂) = <b>${f(p.rho, 2)}</b> &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b> &nbsp;·&nbsp; n = <b>${p.n}</b>`;
    const d = this.data(getZ(this, 4), p, p.n), S = this.stats(d, p), U = S.U;
    const tc = L.tcrit(U.df, p.a), lev = Math.round(100 * (1 - p.a));
    const lo = U.b[1] - tc * U.se[1], hi = U.b[1] + tc * U.se[1];
    this.last = { p, d, S, tc, lo, hi, lev };
    const rejT = Math.abs(S.t) > tc;
    $("i-tcalc").innerHTML = `t = (β̂₁ − c) / se(β̂₁) = (${f(U.b[1])} − (${f(p.c, 1)})) / ${f(U.se[1])} = <span class="l">${f(S.t, 3)}</span><br>
      df = n − k − 1 = ${p.n} − 3 − 1 = ${U.df} &nbsp;·&nbsp; critical |t| at α = ${p.a}: <span class="r">${f(tc, 3)}</span> &nbsp;·&nbsp; p = ${fp(S.pt)} &nbsp; ${verdict(rejT)}`;
    const inside = p.c >= lo && p.c <= hi;
    $("i-cicalc").innerHTML = `${lev}% CI = β̂₁ ± t<sub>crit</sub>·se(β̂₁) = ${f(U.b[1])} ± ${f(tc, 3)} × ${f(U.se[1])} = <span class="l">[${f(lo)}, ${f(hi)}]</span><br>
      c = ${f(p.c, 1)} is ${inside ? "inside" : "outside"} the interval, so the test at α = ${p.a} ${inside ? "fails to reject" : "rejects"}. ${verdict(!inside)}<br>
      <span class="m">This interval ${hi >= p.b1 && lo <= p.b1 ? "contains" : "misses"} the true β₁ = ${f(p.b1, 1)}.</span>`;
    $("i-rhoo").textContent = f(p.rho, 2);
    // standardized coefficients and their link to t
    const X = [d.x1, d.x2, d.x3], nm = ["x₁", "x₂", "x₃"], sdy = L.sd(d.y), sdx = X.map(L.sd);
    const beta = X.map((_, j) => U.b[j + 1] * sdx[j] / sdy);
    const Rj = X.map((xj, j) => L.ols(X.filter((_, k) => k !== j), xj).r2);
    const fac = sdy * Math.sqrt(p.n - 1) / U.rmse;
    const rank = v => { const o = v.map((x, i) => [Math.abs(x), i]).sort((a, b) => b[0] - a[0]); const r = []; o.forEach(([, i], k) => r[i] = k + 1); return r; };
    const tj = [1, 2, 3].map(j => U.t[j]), rB = rank(beta), rT = rank(tj);
    const B = { beta };
    $("i-beta").innerHTML = `<thead><tr><th scope="col">Variable</th><th scope="col">β̂ⱼ</th><th scope="col">SD(xⱼ)</th><th scope="col">Betaⱼ</th><th scope="col">Rⱼ²</th><th scope="col">tⱼ</th><th scope="col">Betaⱼ·√(1 − Rⱼ²)·k</th><th scope="col">rank |Beta| / |t|</th></tr></thead><tbody>` +
      X.map((_, j) => `<tr${rB[j] !== rT[j] ? ' class="hl"' : ""}><td>${nm[j]}</td><td>${f(U.b[j + 1], 4)}</td><td>${f(sdx[j], 3)}</td><td><b>${f(beta[j], 4)}</b></td><td>${f(Rj[j], 4)}</td><td><b>${f(tj[j], 3)}</b></td><td>${f(beta[j] * Math.sqrt(1 - Rj[j]) * fac, 3)}</td><td>${rB[j]} / ${rT[j]}</td></tr>`).join("") + "</tbody>";
    const top = rB.indexOf(1), agree = rB.every((r, j) => r === rT[j]);
    $("i-betacalc").innerHTML = `SD(y) = ${f(sdy, 3)} &nbsp;·&nbsp; σ̂ = ${f(U.rmse, 3)} &nbsp;·&nbsp; common factor k = SD(y)·√(n − 1)/σ̂ = ${f(sdy, 3)} × √${p.n - 1} / ${f(U.rmse, 3)} = <span class="l">${f(fac, 3)}</span><br>
      <span class="m">Betaⱼ = β̂ⱼ·SD(xⱼ)/SD(y). The column Betaⱼ·√(1 − Rⱼ²)·k reproduces t exactly.</span><br>
      Largest standardized effect: ${nm[top]}. A one-SD rise in ${nm[top]} (${f(sdx[top], 2)} units) moves y by ${f(beta[top], 3)} SDs of y (${f(beta[top] * sdy, 2)} units), holding the others fixed.<br>
      ${agree ? `<span class="l">Here |t| and |Beta| rank the variables the same way.</span>` : `<span class="s">Here the rankings differ (highlighted rows): collinearity shrinks √(1 − Rⱼ²) for some variables, lowering their t relative to their Beta.</span>`}`;
    $("i-tab").innerHTML = L.regTable([{ title: "regress y x1 x2 x3", cls: "c-long", R: U, names: ["x1", "x2", "x3"] }], [["x1", "x₁"], ["x2", "x₂"], ["x3", "x₃"], ["_cons", "constant"]], [
      ["R²", m => f(m.R.r2, 4)], ["Root MSE (σ̂)", m => f(m.R.rmse, 3)], ["df residual", m => m.R.df]]);
    $("i-stata").textContent = [`. regress y x1 x2 x3${lev === 95 ? "" : `, level(${lev})`}`, "", L.stataOut(U, "y", ["x1", "x2", "x3"], 1 - p.a), "",
      `. test x1 = ${f(p.c, 1)}                  // F(1, ${U.df}) = ${f(S.t ** 2, 2)} = t², Prob > F = ${pS(S.pt)}`,
      `. lincom x1 - (${f(p.c, 1)})              // estimate ${f(U.b[1] - p.c, 4)}, se ${f(U.se[1], 4)}, t = ${f(S.t, 2)}`, "",
      `. regress y x1 x2 x3, beta       // Beta: x1 ${f(B.beta[0], 4)}, x2 ${f(B.beta[1], 4)}, x3 ${f(B.beta[2], 4)}`,
      ". foreach v in y x1 x2 x3 {",
      ".     egen z`v' = std(`v')",
      ". }",
      ". regress zy zx1 zx2 zx3, noconstant   // the same Betas as slopes"].join("\n");
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("i-cvT"))) return;
    const { p, S, tc, lo, hi, lev } = this.last, df = S.U.df, rej = L.alpha(css("--reject"), 0.35);
    const lim = Math.min(14, Math.max(4.5, Math.abs(S.t) + 0.8));
    let P = L.chart($("i-cvT"), [-lim, lim], [0, L.tpdf(0, df) * 1.15], { xlab: `t under H₀ (df = ${df})`, ylab: "density" });
    const pdf = x => L.tpdf(x, df);
    L.area(P, pdf, -lim, -tc, rej); L.area(P, pdf, tc, lim, rej);
    L.curve(P, pdf, css("--ink"), { width: 2 });
    L.vline(P, -tc, css("--reject"), { width: 1.2, dash: [3, 3] }); L.vline(P, tc, css("--reject"), { width: 1.2, dash: [3, 3], label: "±" + f(tc, 2), row: 1 });
    if (Math.abs(S.t) <= lim) L.vline(P, S.t, css("--long"), { width: 2.5, label: "t = " + f(S.t, 2) });
    else L.label(P, `t = ${f(S.t, 2)} (off the chart ${S.t > 0 ? "→" : "←"})`, S.t > 0 ? P.w - P.m.r : P.m.l, P.m.t + 2, css("--long"), S.t > 0 ? "right" : "left");
    // CI strip
    P = L.chart($("i-cvCI"), L.range([[lo, hi, p.c, p.b1]], 0.15), [0, 1], { noY: true, xlab: "β₁" });
    const { ctx } = P, y0 = P.Y(0.5);
    ctx.strokeStyle = css("--long"); ctx.lineWidth = 6; ctx.lineCap = "round"; ctx.beginPath(); ctx.moveTo(P.X(lo), y0); ctx.lineTo(P.X(hi), y0); ctx.stroke(); ctx.lineCap = "butt";
    ctx.fillStyle = css("--surface"); ctx.strokeStyle = css("--long"); ctx.lineWidth = 2.5; ctx.beginPath(); ctx.arc(P.X(S.U.b[1]), y0, 6, 0, 7); ctx.fill(); ctx.stroke();
    L.vline(P, p.c, css("--short"), { width: 2.5, label: "c = " + f(p.c, 1) });
    L.vline(P, p.b1, css("--ink"), { width: 1.5, dash: [4, 3], label: "true β₁", row: 1 });
    L.label(P, `${lev}% CI`, P.X(lo), y0 + 10, css("--long"));
    // MC
    const cv = $("i-cvMC");
    if (!this.mc) { L.message(cv, "Press “Run 100 samples” to draw 100 new samples and their confidence intervals."); $("i-mcstats").innerHTML = ""; return; }
    const mc = this.mc, all = mc.ci.flat().concat([mc.p.b1, mc.p.c]);
    P = L.chart(cv, L.range([all], 0.05), [0, mc.ci.length + 1], { xlab: "β₁", noY: true });
    mc.ci.forEach(([a, b], i) => {
      const hit = a <= mc.p.b1 && mc.p.b1 <= b; P.ctx.strokeStyle = hit ? css("--long") : css("--reject"); P.ctx.lineWidth = hit ? 1.6 : 2.4;
      P.ctx.beginPath(); P.ctx.moveTo(P.X(a), P.Y(i + 1)); P.ctx.lineTo(P.X(b), P.Y(i + 1)); P.ctx.stroke();
    });
    L.vline(P, mc.p.b1, css("--ink"), { width: 1.5, label: "true β₁" });
    if (Math.abs(mc.p.c - mc.p.b1) > 1e-9) L.vline(P, mc.p.c, css("--short"), { width: 1.5, dash: [4, 3], label: "c", row: 1 });
    const isNull = Math.abs(mc.p.c - mc.p.b1) < 1e-9, a = mc.p.a, levP = Math.round(100 * (1 - a)), exp = Math.round(100 * a);
    $("i-mcstats").innerHTML = stat("intervals that miss the true β₁ (red)", `${mc.R - mc.cover} of ${mc.R}  (expected about ${exp})`) +
      stat("intervals that contain the true β₁", `${mc.cover} of ${mc.R}  (target ${levP}%)`) +
      stat(`rejected H₀: β₁ = ${f(mc.p.c, 1)}`, `${mc.rejT} of ${mc.R}` + (isNull ? ` (H₀ true: type I errors, expected about ${exp})` : " (H₀ false: this is power)"));
  },
  runMC() {
    const p = this.P(), R = 100, ci = []; let cover = 0, rT = 0, tc = null;
    this.runs = (this.runs || 0) + 1;                // each click draws a fresh batch of 100
    for (let r = 0; r < R; r++) {
      const S = this.stats(this.data(L.normals(this.seed + 3000 + 1000 * this.runs + r, p.n, 4), p, p.n), p), U = S.U;
      if (tc === null) tc = L.tcrit(U.df, p.a);
      const a = U.b[1] - tc * U.se[1], b = U.b[1] + tc * U.se[1];
      ci.push([a, b]);
      if (a <= p.b1 && p.b1 <= b) cover++;
      if (Math.abs(S.t) > tc) rT++;
    }
    this.mc = { p, ci, R, cover, rejT: rT };
  }
};
wire("inf", inf, ["i-b1", "i-c", "i-a", "i-sig", "i-n", "i-rho"], "i");

// =====================================================================
// 3b. Inference: joint F-tests
// =====================================================================
const jf = {
  seed: 31337, Z: null, mc: null, last: null,
  P() { return { b2: num("j-b2"), b3: num("j-b3"), rho: num("j-rho"), sig: num("j-sig"), n: num("j-n"), a: num("j-a") }; },
  data(Z, p, n) {
    const s = Math.sqrt(1 - p.rho * p.rho), x1 = new Float64Array(n), x2 = new Float64Array(n), x3 = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      x1[i] = 10 + 2 * Z[0][i]; x2[i] = 20 + 3 * Z[1][i]; x3[i] = 30 + 3 * (p.rho * Z[1][i] + s * Z[2][i]);
      y[i] = 100 - x1[i] + p.b2 * x2[i] + p.b3 * x3[i] + p.sig * Z[3][i];
    }
    return { x1, x2, x3, y };
  },
  stats(d, p) {
    const U = L.ols([d.x1, d.x2, d.x3], d.y), Rr = L.ols([d.x1], d.y);
    const F = ((Rr.ssr - U.ssr) / 2) / (U.ssr / U.df);
    return { U, Rr, F, pF: L.pF(F, 2, U.df) };
  },
  render() {
    const p = this.P();
    $("j-b2o").textContent = f(p.b2, 1); $("j-b3o").textContent = f(p.b3, 1); $("j-rhoo").textContent = f(p.rho, 2); $("j-sigo").textContent = f(p.sig, 1);
    $("j-dgp").innerHTML = `True model: y = 100 − 1.0·x₁ <b>${sgn(p.b2)}</b>·x₂ <b>${sgn(p.b3)}</b>·x₃ + u &nbsp;·&nbsp; corr(x₂, x₃) = <b>${f(p.rho, 2)}</b> &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b> &nbsp;·&nbsp; n = <b>${p.n}</b> &nbsp;·&nbsp; H₀: β₂ = β₃ = 0 is <b>${p.b2 === 0 && p.b3 === 0 ? "true" : "false"}</b>`;
    const d = this.data(getZ(this, 4), p, p.n), S = this.stats(d, p), U = S.U, Rr = S.Rr;
    const tc = L.tcrit(U.df, p.a), Fc = L.Fcrit(2, U.df, p.a);
    this.last = { p, S, tc, Fc };
    $("j-tab").innerHTML = L.regTable([
      { title: "Restricted: y on x₁ (H₀ imposed)", cls: "c-short", R: Rr, names: ["x1"], missing: "dropped" },
      { title: "Unrestricted: y on x₁, x₂, x₃", cls: "c-long", R: U, names: ["x1", "x2", "x3"] }],
      [["x1", "x₁"], ["x2", "x₂"], ["x3", "x₃"], ["_cons", "constant"]],
      [["SSR", m => `<b>${f(m.R.ssr, 1)}</b>`], ["R²", m => f(m.R.r2, 4)], ["df residual (n − k − 1)", m => m.R.df], ["Root MSE (σ̂)", m => f(m.R.rmse, 3)]]);
    const gap = Rr.ssr - U.ssr, mx = Rr.ssr, w = v => (100 * v / mx).toFixed(2) + "%";
    $("j-bars").innerHTML =
      `<div class="bar"><span>SSR restricted</span><span class="track"><span class="fill" style="width:100%;background:var(--short)"></span></span><span class="num">${f(Rr.ssr, 0)}</span></div>
       <div class="bar"><span>SSR unrestricted</span><span class="track"><span class="fill" style="width:${w(U.ssr)};background:var(--long)"></span></span><span class="num">${f(U.ssr, 0)}</span></div>
       <div class="bar"><span>increase from dropping x₂, x₃</span><span class="track"><span class="fill" style="left:${w(U.ssr)};width:${w(gap)};background:var(--reject);opacity:.7"></span></span><span class="num">${f(gap, 0)}</span></div>`;
    const rejF = S.F > Fc, t2 = U.t[2], t3 = U.t[3], s2 = Math.abs(t2) > tc, s3 = Math.abs(t3) > tc;
    const disagree = rejF && !s2 && !s3 ? `<br><span class="l">The two t-tests say neither variable matters; the F-test says that together they clearly do.</span>` :
      !rejF && (s2 || s3) ? `<br><span class="s">Here a t-test rejects but F does not: one variable looks significant on its own, but the pair as a whole adds too little.</span>` : "";
    $("j-calc").innerHTML = `F = [(${f(Rr.ssr, 1)} − ${f(U.ssr, 1)}) / 2] / [${f(U.ssr, 1)} / ${U.df}] = ${f(gap / 2, 1)} / ${f(U.ssr / U.df, 2)} = <span class="l">${f(S.F, 3)}</span><br>
      <span class="m">R² version: [(${f(U.r2, 4)} − ${f(Rr.r2, 4)}) / 2] / [(1 − ${f(U.r2, 4)}) / ${U.df}] = ${f(((U.r2 - Rr.r2) / 2) / ((1 - U.r2) / U.df), 3)}</span><br>
      critical F(2, ${U.df}) at α = ${p.a}: <span class="r">${f(Fc, 3)}</span> &nbsp;·&nbsp; p = ${fp(S.pF)} &nbsp; ${verdict(rejF)}<br><br>
      Individual t-tests (critical |t| = ${f(tc, 2)}):<br>
      t₂ = ${f(t2, 2)} (p = ${fp(U.p[2])}) ${verdict(s2)} &nbsp; t₃ = ${f(t3, 2)} (p = ${fp(U.p[3])}) ${verdict(s3)}${disagree}`;
    $("j-stata").textContent = [". regress y x1 x2 x3             // unrestricted", "", L.stataOut(U, "y", ["x1", "x2", "x3"]), "",
      `. test x2 x3                     // F(2, ${U.df}) = ${f(S.F, 2)}, Prob > F = ${pS(S.pF)}`,
      `. regress y x1                   // restricted: SSR = ${f(Rr.ssr, 1)} vs ${f(U.ssr, 1)} unrestricted`].join("\n");
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("j-cvF"))) return;
    const { S, Fc } = this.last, df = S.U.df, lc = css("--long");
    const fmax = Math.max(6, Fc * 1.8, Math.min(S.F * 1.15, 40)), fpdf = x => L.Fpdf(Math.max(x, 1e-6), 2, df);
    let P = L.chart($("j-cvF"), [0, fmax], [0, 1.1], { xlab: `F under H₀ (2, ${df})`, ylab: "density" });
    L.area(P, fpdf, Fc, fmax, L.alpha(css("--reject"), 0.35)); L.curve(P, fpdf, css("--ink"), { width: 2 });
    L.vline(P, Fc, css("--reject"), { width: 1.2, dash: [3, 3], label: "critical " + f(Fc, 2), row: 1 });
    if (S.F <= fmax) L.vline(P, S.F, lc, { width: 2.5, label: "F = " + f(S.F, 2) });
    else L.label(P, `F = ${f(S.F, 1)} (off the chart →)`, P.w - P.m.r, P.m.t + 2, lc, "right");
    const cv = $("j-cvMC");
    if (!this.mc) { L.message(cv, "Press “Run 500 samples” to see how often the t-tests and the F-test disagree."); $("j-mcstats").innerHTML = ""; return; }
    const mc = this.mc, lim = Math.max(mc.tc * 1.6, ...mc.t2.map(Math.abs), ...mc.t3.map(Math.abs)) * 1.05;
    P = L.chart(cv, [-lim, lim], [-lim, lim], { xlab: "t-statistic on x₂", ylab: "t-statistic on x₃", zeroY: true });
    const c = P.ctx; c.save(); c.setLineDash([5, 4]); c.strokeStyle = css("--ink"); c.lineWidth = 1.5;
    c.strokeRect(P.X(-mc.tc), P.Y(mc.tc), P.X(mc.tc) - P.X(-mc.tc), P.Y(-mc.tc) - P.Y(mc.tc)); c.restore();
    L.dots(P, mc.t2, mc.t3, i => mc.rej[i] ? css("--reject") : css("--muted"), { alpha: 0.7, r: 2.6 });
    L.label(P, "both t insignificant", P.X(-mc.tc), P.Y(mc.tc) + 3, css("--ink"));
    const N = mc.t2.length, nullTrue = mc.p.b2 === 0 && mc.p.b3 === 0;
    $("j-mcstats").innerHTML = stat("F rejects H₀", `${mc.nF} of ${N}` + (nullTrue ? ` (H₀ true: expected about ${Math.round(N * mc.p.a)})` : "")) +
      stat("t₂ significant", `${mc.n2} of ${N}`) + stat("t₃ significant", `${mc.n3} of ${N}`) +
      stat("F rejects, both t insignificant", `${mc.nBox} of ${N}`) + stat("a t rejects, F does not", `${mc.nRev} of ${N}`);
  },
  runMC() {
    const p = this.P(), R = 500, t2 = [], t3 = [], rej = []; let nF = 0, n2 = 0, n3 = 0, nBox = 0, nRev = 0, tc = null, Fc = null;
    this.runs = (this.runs || 0) + 1;
    for (let r = 0; r < R; r++) {
      const S = this.stats(this.data(L.normals(this.seed + 7000 + 1000 * this.runs + r, p.n, 4), p, p.n), p), U = S.U;
      if (tc === null) { tc = L.tcrit(U.df, p.a); Fc = L.Fcrit(2, U.df, p.a); }
      const a = Math.abs(U.t[2]) > tc, b = Math.abs(U.t[3]) > tc, F = S.F > Fc;
      t2.push(U.t[2]); t3.push(U.t[3]); rej.push(F);
      nF += F; n2 += a; n3 += b; nBox += (F && !a && !b); nRev += (!F && (a || b));
    }
    this.mc = { p, t2, t3, rej, tc, nF, n2, n3, nBox, nRev };
  }
};
wire("jf", jf, ["j-b2", "j-b3", "j-rho", "j-sig", "j-n", "j-a"], "j");

// =====================================================================
// 4. Quadratics, adjusted R² & prediction
// =====================================================================
const form = {
  seed: 16180, Z: null, mc: null, last: null,
  P() { return { b: num("q-b"), q: num("q-q"), sig: num("q-sig"), n: num("q-n"), x0: num("q-x0"), k: num("q-k") }; },
  data(Z, p, n) {
    const x = new Float64Array(n), x2 = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) { x[i] = 10 + 3 * Z[0][i]; x2[i] = x[i] * x[i]; y[i] = 50 + p.b * x[i] + p.q * x2[i] + p.sig * Z[1][i]; }
    return { x, x2, y };
  },
  runMC() {
    const p = this.P(), R = 500, t = []; let rej = 0, tc = null;
    this.runs = (this.runs || 0) + 1;
    for (let r = 0; r < R; r++) {
      const d = this.data(L.normals(this.seed + 9000 + 1000 * this.runs + r, p.n, 2), p, p.n), Q = L.ols([d.x, d.x2], d.y);
      if (tc === null) tc = L.tcrit(Q.df, 0.05);
      t.push(Q.t[2]); if (Math.abs(Q.t[2]) > tc) rej++;
    }
    this.mc = { p, t, rej, tc, df: p.n - 3 };
  },
  render() {
    const p = this.P(), Z = getZ(this, 22), n = p.n;
    $("q-bo").textContent = f(p.b, 1); $("q-qo").textContent = f(p.q, 2); $("q-sigo").textContent = f(p.sig, 1); $("q-x0o").textContent = f(p.x0, 1); $("q-ko").textContent = p.k;
    $("q-dgp").innerHTML = `True model: y = 50 <b>${sgn(p.b)}</b>·x <b>${sgn(p.q, 2)}</b>·x² + u &nbsp;·&nbsp; x ~ N(10, 3²) &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b> &nbsp;·&nbsp; n = <b>${n}</b>`;
    const { x, x2, y } = this.data(Z, p, n);
    const noise = Array.from({ length: 20 }, (_, j) => Z[2 + j].subarray(0, n));
    const Lin = L.ols([x], y), Q = L.ols([x, x2], y), path = [];
    const kmax = Math.min(20, n - 5);                // keep at least 2 residual df: n − (3 + k) ≥ 2
    for (let j = 0; j <= kmax; j++) { const R = j ? L.ols([x, x2, ...noise.slice(0, j)], y) : Q; if (!R) break; path.push([R.r2, R.adj]); }
    const kUse = Math.min(p.k, path.length - 1);
    if (kUse < p.k) $("q-ko").textContent = `${p.k} (max ${kUse} with n = ${n})`;
    const Qk = kUse ? L.ols([x, x2, ...noise.slice(0, kUse)], y) : null;
    // marginal effect, turning point, prediction
    const V = Q.V, x0 = p.x0, ME = Q.b[1] + 2 * Q.b[2] * x0;
    const seME = Math.sqrt(V[1][1] + 4 * x0 * x0 * V[2][2] + 4 * x0 * V[1][2]);
    const g = [1, x0, x0 * x0], y0 = g.reduce((s, v, j) => s + v * Q.b[j], 0);
    const seY = Math.sqrt(g.reduce((s, a, i) => s + a * g.reduce((t, b, j) => t + b * V[i][j], 0), 0));
    const seE = Math.sqrt(seY ** 2 + Q.rmse ** 2), tc = L.tcrit(Q.df, 0.05);
    const tp = -Q.b[1] / (2 * Q.b[2]), [xmin, xmax] = L.range([x], 0);
    this.last = { p, x, x2, y, Lin, Q, Qk, path, ME, seME, y0, seY, seE, tc, tp, xmin, xmax };
    const models = [{ title: "Linear: y on x", cls: "c-short", R: Lin, names: ["x"] }, { title: "Quadratic: y on x, x²", cls: "c-long", R: Q, names: ["x", "x2"], dec: 4 }];
    if (Qk) models.push({ title: `Quadratic + ${kUse} noise`, cls: "c-long", R: Qk, names: ["x", "x2"], dec: 4 });
    $("q-tab").innerHTML = L.regTable(models, [["x", "x"], ["x2", "x²"], ["_cons", "constant"]], [
      ["R²", m => f(m.R.r2, 4)], ["Adjusted R²", m => f(m.R.adj, 4)], ["Root MSE (σ̂)", m => f(m.R.rmse, 3)], ["regressors k", m => m.R.k - 1], ["df residual", m => m.R.df]]) +
      (Qk ? `<caption style="caption-side:bottom;text-align:left;font-family:var(--f-body);font-size:12.5px;color:var(--muted);padding-top:6px">Coefficients on the ${kUse} noise regressors are not shown.</caption>` : "");
    const trueME = p.b + 2 * p.q * x0, inRange = isFinite(tp) && tp >= xmin && tp <= xmax;
    $("q-calc").innerHTML = `<b>Marginal effect at x = ${f(x0, 1)}</b><br>
      ∂ŷ/∂x = β̂₁ + 2β̂₂·x = ${f(Q.b[1], 3)} + 2 × ${f(Q.b[2], 4)} × ${f(x0, 1)} = <span class="l">${f(ME, 3)}</span> <span class="m">(se ${f(seME, 3)}; true ${f(trueME, 3)})</span><br>
      <span class="m">The linear model claims one slope everywhere: </span><span class="s">${f(Lin.b[1], 3)}</span><br>
      Turning point x* = −β̂₁ / (2β̂₂) = ${f(tp, 2)} <span class="m">${inRange ? "(inside the data range)" : `(outside the data, x ∈ [${f(xmin, 1)}, ${f(xmax, 1)}]: do not interpret)`}</span><br><br>
      <b>Prediction at x = ${f(x0, 1)}</b><br>
      ŷ₀ = ${f(y0, 2)} <span class="m">(true E[y | x₀] = ${f(50 + p.b * x0 + p.q * x0 * x0, 2)})</span><br>
      se(ŷ₀) = ${f(seY, 3)} &nbsp;·&nbsp; σ̂ = ${f(Q.rmse, 3)} &nbsp;·&nbsp; se(ê₀) = √(se(ŷ₀)² + σ̂²) = ${f(seE, 3)}<br>
      95% CI for the mean: <span class="l">[${f(y0 - tc * seY, 2)}, ${f(y0 + tc * seY, 2)}]</span><br>
      95% interval for one new observation: <span class="l">[${f(y0 - tc * seE, 2)}, ${f(y0 + tc * seE, 2)}]</span>`;
    $("q-stata").textContent = [". gen x2 = x^2", ". regress y x x2", "", L.stataOut(Q, "y", ["x", "x2"]), "",
      `. lincom x + 2*${f(p.x0, 1)}*x2              // ∂ŷ/∂x at x = ${f(p.x0, 1)}: ${f(ME, 4)} (se ${f(seME, 4)})`,
      `. lincom _cons + ${f(p.x0, 1)}*x + ${f(p.x0 * p.x0, 2)}*x2   // ŷ at x = ${f(p.x0, 1)}: ${f(y0, 3)} (se ${f(seY, 3)})`,
      `. display -_b[x]/(2*_b[x2])        // turning point = ${f(tp, 3)}`].join("\n");
    const tq = L.tcrit(Q.df, 0.05), rejQ = Math.abs(Q.t[2]) > tq;
    $("q-curv").innerHTML = `Quadratic model: β̂₂ = ${f(Q.b[2], 4)}, se(β̂₂) = ${f(Q.se[2], 4)}<br>
      t = ${f(Q.b[2], 4)} / ${f(Q.se[2], 4)} = <span class="l">${f(Q.t[2], 3)}</span> &nbsp;·&nbsp; df = ${Q.df} &nbsp;·&nbsp; critical |t| at 5%: <span class="r">${f(tq, 3)}</span> &nbsp;·&nbsp; p = ${fp(Q.p[2])} &nbsp;${verdict(rejQ)}<br>
      <span class="${rejQ ? "l" : "m"}">${rejQ ? "The curvature is statistically significant: the straight line is the wrong functional form." : "No significant curvature in this sample: the straight line is not rejected."}</span>
      <span class="m">${p.q === 0 ? (rejQ ? " Here the true β₂ is 0, so this rejection is a type I error (it happens 5% of the time)." : " The true β₂ is 0, so this is the right call.") : (rejQ ? "" : ` But the true β₂ is ${f(p.q, 2)}: the test missed real curvature (a type II error).`)}</span>`;
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("q-cvFit"))) return;
    const { p, x, y, Lin, Q, path, ME, y0, tc, tp, xmin, xmax } = this.last, V = Q.V;
    const yhat = v => Q.b[0] + Q.b[1] * v + Q.b[2] * v * v;
    const seAt = v => { const g = [1, v, v * v]; return Math.sqrt(g.reduce((s, a, i) => s + a * g.reduce((t, b, j) => t + b * V[i][j], 0), 0)); };
    const xr = L.range([x], 0.04, [p.x0]), yr = L.range([y], 0.08);
    let P = L.chart($("q-cvFit"), xr, yr, { xlab: "x", ylab: "y" });
    const lc = css("--long");
    L.band(P, v => yhat(v) - tc * Math.sqrt(seAt(v) ** 2 + Q.rmse ** 2), v => yhat(v) + tc * Math.sqrt(seAt(v) ** 2 + Q.rmse ** 2), L.alpha(lc, 0.12));
    L.band(P, v => yhat(v) - tc * seAt(v), v => yhat(v) + tc * seAt(v), L.alpha(lc, 0.35));
    L.dots(P, x, y, css("--dot"), { alpha: 0.55 });
    L.curve(P, v => Lin.b[0] + Lin.b[1] * v, css("--short"), { N: 2 });
    L.curve(P, yhat, lc);
    const hw = (xr[1] - xr[0]) * 0.12;
    P.ctx.save(); P.ctx.strokeStyle = css("--ink"); P.ctx.lineWidth = 2; P.ctx.beginPath(); P.ctx.moveTo(P.X(p.x0 - hw), P.Y(y0 - ME * hw)); P.ctx.lineTo(P.X(p.x0 + hw), P.Y(y0 + ME * hw)); P.ctx.stroke();
    P.ctx.fillStyle = css("--ink"); P.ctx.beginPath(); P.ctx.arc(P.X(p.x0), P.Y(y0), 4, 0, 7); P.ctx.fill(); P.ctx.restore();
    if (isFinite(tp) && tp >= xmin && tp <= xmax) L.vline(P, tp, css("--muted"), { width: 1, dash: [3, 3], label: "turning point", row: 0 });
    // residuals of the linear model + binned means
    const res = Lin.res;
    P = L.chart($("q-cvRes"), L.range([x], 0.04), L.range([res], 0.08), { xlab: "x", ylab: "residual (linear model)", zeroY: true });
    L.dots(P, x, res, css("--dot"), { alpha: 0.55 });
    const B = 10, bw = (xmax - xmin) / B, sum = new Array(B).fill(0), cnt = new Array(B).fill(0);
    for (let i = 0; i < x.length; i++) { const b = Math.min(B - 1, Math.floor((x[i] - xmin) / bw)); sum[b] += res[i]; cnt[b]++; }
    L.clip(P, ctx => { ctx.strokeStyle = css("--short"); ctx.lineWidth = 2.5; ctx.beginPath(); let st = false;
      for (let b = 0; b < B; b++) { if (cnt[b] < 3) continue; const xx = P.X(xmin + (b + 0.5) * bw), yy = P.Y(sum[b] / cnt[b]); st ? ctx.lineTo(xx, yy) : ctx.moveTo(xx, yy); st = true; }
      ctx.stroke(); });
    L.label(P, "binned mean", P.m.l + 4, P.m.t + 4, css("--short"));
    // R² path
    const all = path.flat(), yr2 = L.range([all], 0.15);
    P = L.chart($("q-cvR2"), [-0.5, 20.5], yr2, { xlab: "irrelevant regressors added", ylab: "R²", xticks: [0, 5, 10, 15, 20] });
    for (const [idx, col] of [[0, css("--short")], [1, css("--long")]]) {
      L.clip(P, ctx => { ctx.strokeStyle = col; ctx.lineWidth = 2.5; ctx.beginPath(); path.forEach((r, j) => j ? ctx.lineTo(P.X(j), P.Y(r[idx])) : ctx.moveTo(P.X(j), P.Y(r[idx]))); ctx.stroke();
        ctx.fillStyle = col; path.forEach((r, j) => { ctx.beginPath(); ctx.arc(P.X(j), P.Y(r[idx]), j === Math.min(p.k, path.length - 1) ? 5 : 2.2, 0, 7); ctx.fill(); }); });
    }
    L.vline(P, Math.min(p.k, path.length - 1), css("--muted"), { width: 1, dash: [3, 3] });
    // repeated samples: t on x²
    const cvq = $("q-cvMC");
    if (!this.mc) { L.message(cvq, "Press “Run 500 samples” to see how often the t-test on x² detects the curvature."); $("q-mcstats").innerHTML = ""; return; }
    const mc = this.mc, lim = Math.max(5, mc.tc + 1.5, ...mc.t.map(v => Math.abs(v) + 0.5)), nb = 50, hwq = 2 * lim / nb;
    const tpdf = v => L.tpdf(v, mc.df), dens = L.histMax(mc.t, -lim, lim, nb) / (mc.t.length * hwq);
    P = L.chart(cvq, [-lim, lim], [0, Math.max(dens, tpdf(0)) * 1.12], { xlab: "t-statistic on x²", ylab: "density" });
    const rc = L.alpha(css("--reject"), 0.25);
    L.area(P, tpdf, -lim, -mc.tc, rc); L.area(P, tpdf, mc.tc, lim, rc);
    L.hist(P, mc.t, nb, css("--long"), { scale: 1 / (mc.t.length * hwq), alpha: 0.5 });
    L.curve(P, tpdf, css("--ink"), { width: 2 });
    L.vline(P, -mc.tc, css("--reject"), { width: 1.2, dash: [3, 3] }); L.vline(P, mc.tc, css("--reject"), { width: 1.2, dash: [3, 3], label: "±" + f(mc.tc, 2) });
    const Nq = mc.t.length, nul = mc.p.q === 0;
    $("q-mcstats").innerHTML = stat("t-test rejects H₀: β₂ = 0", `${mc.rej} of ${Nq}`) +
      stat(nul ? "true β₂ = 0, so these are type I errors" : `true β₂ = ${f(mc.p.q, 2)}, so this is power`, nul ? `expected about ${Math.round(Nq * 0.05)}` : `${pct(mc.rej / Nq)} of samples detect the curvature`);
  }
};
wire("form", form, ["q-b", "q-q", "q-sig", "q-n", "q-x0", "q-k"], "q");

// =====================================================================
// 5. Heteroskedasticity
// =====================================================================
const het = {
  seed: 14142, Z: null, mc: null, last: null,
  P() { return { g: num("h-g"), sig: num("h-sig"), n: num("h-n"), shape: $("h-shape-mid").checked ? "mid" : "fan" }; },
  sdu(p, x1) {                                    // both patterns keep E[Var(u|x)] = σ²
    const z = (x1 - 10) / 2;
    return p.shape === "mid" ? p.sig * Math.exp(-p.g * z * z / 2) * Math.pow(1 + 2 * p.g, 0.25) : p.sig * Math.exp(p.g * z - p.g * p.g);
  },
  data(Z, p, n) {
    const s = Math.sqrt(1 - 0.09), x1 = new Float64Array(n), x2 = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      x1[i] = 10 + 2 * Z[0][i]; x2[i] = 20 + 3 * (0.3 * Z[0][i] + s * Z[1][i]);
      y[i] = 100 - x1[i] + 2 * x2[i] + this.sdu(p, x1[i]) * Z[2][i];
    }
    return { x1, x2, y };
  },
  tests(d, R) {
    const n = d.y.length, e2 = R.res.map(v => v * v), fit2 = R.fit.map(v => v * v);
    const bp = L.ols([d.x1, d.x2], e2), wh = L.ols([R.fit, fit2], e2);
    return { bp, wh, LMbp: n * bp.r2, pbp: L.pChi(n * bp.r2, 2), LMwh: n * wh.r2, pwh: L.pChi(n * wh.r2, 2), e2 };
  },
  render() {
    const p = this.P();
    $("h-go").textContent = f(p.g, 2); $("h-sigo").textContent = f(p.sig, 1);
    $("h-dgp").innerHTML = `True model: y = 100 <b>− 1.0</b>·x₁ <b>+ 2.0</b>·x₂ + u &nbsp;·&nbsp; ${p.shape === "mid" ? `SD(u | x₁) ∝ exp(−<b>${f(p.g, 2)}</b>·z²/2), z = (x₁ − 10)/2: largest in the middle` : `SD(u | x₁) = σ·exp(<b>${f(p.g, 2)}</b>·(x₁ − 10)/2 − γ²): grows with x₁`} &nbsp;·&nbsp; ${p.g === 0 ? "<b>homoskedastic</b>" : "<b>heteroskedastic</b>"} &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b> &nbsp;·&nbsp; n = <b>${p.n}</b>`;
    const d = this.data(getZ(this, 3), p, p.n), R = L.ols([d.x1, d.x2], d.y, { robust: true }), T = this.tests(d, R);
    const tc = L.tcrit(R.df, 0.05);
    this.last = { p, d, R, T };
    const ci = (m, j) => { const se = m.robust ? m.R.seR[j] : m.R.se[j]; return `[${f(m.R.b[j] - tc * se)}, ${f(m.R.b[j] + tc * se)}]`; };
    $("h-tab").innerHTML = L.regTable([{ title: "Usual SEs", cls: "c-short", R, names: ["x1", "x2"] }, { title: "Robust SEs (HC1)", cls: "c-long", R, names: ["x1", "x2"], robust: true }],
      [["x1", "x₁"], ["x2", "x₂"], ["_cons", "constant"]], [["95% CI for β₁", m => ci(m, 1)], ["95% CI for β₂", m => ci(m, 2)], ["se ratio robust / usual (x₁)", () => f(R.seR[1] / R.se[1], 2)], ["R²", () => f(R.r2, 4)], ["Root MSE (σ̂)", () => f(R.rmse, 3)]]);
    $("h-stata").textContent = [". regress y x1 x2", "", L.stataOut(R, "y", ["x1", "x2"]), "",
      ". predict uhat, residuals", ". scatter uhat x1, yline(0)", ". gen uhat2 = uhat^2", ". twoway (scatter uhat2 x1) (lfit uhat2 x1)", ". rvfplot, yline(0)", "",
      `. estat hettest, rhs iid         // Breusch–Pagan: chi2(2) = ${f(T.LMbp, 2)}, Prob > chi2 = ${pS(T.pbp)}`,
      ". estat imtest, white            // full White test (the page shows the special form)", "",
      ". regress y x1 x2, vce(robust)", "", L.stataOut(R, "y", ["x1", "x2"], 0.95, true)].join("\n");
    const c2 = L.chiCrit(2, 0.05);
    $("h-tests").innerHTML = `<b>Breusch–Pagan</b>: regress û² on x₁, x₂ &nbsp;→&nbsp; R²<sub>û²</sub> = ${f(T.bp.r2, 4)}<br>
      LM = n · R²<sub>û²</sub> = ${p.n} × ${f(T.bp.r2, 4)} = <span class="l">${f(T.LMbp, 2)}</span> ~ χ²(2) under H₀ &nbsp;·&nbsp; critical ${f(c2, 2)} &nbsp;·&nbsp; p = ${fp(T.pbp)} ${verdict(T.pbp < 0.05)}<br>
      <span class="m">F version: F(2, ${T.bp.df}) = ${f(T.bp.F, 2)}, p = ${fp(T.bp.pF)}</span><br><br>
      <b>White test (special form)</b>: regress û² on ŷ, ŷ² &nbsp;→&nbsp; R²<sub>û²</sub> = ${f(T.wh.r2, 4)}<br>
      LM = n · R²<sub>û²</sub> = <span class="l">${f(T.LMwh, 2)}</span> ~ χ²(2) &nbsp;·&nbsp; p = ${fp(T.pwh)} ${verdict(T.pwh < 0.05)}<br>
      <span class="m">H₀ in both: homoskedasticity, Var(u | x) = σ². Rejecting means: use robust standard errors.</span>` +
      (T.pbp < 0.05 && T.pwh >= 0.05 ? `<br><span class="m">Why the tests disagree here: the variance depends on x₁ only, but ŷ is driven mostly by x₂ (2·x₂ moves three times as much as x₁). The special-form White test looks only at ŷ, so it misses this pattern. A test is only as good as the variables it looks at.</span>` : "") +
      (p.shape === "mid" && p.g > 0 && T.pbp >= 0.05 ? `<br><span class="m">Why Breusch–Pagan misses it: it looks for variance that rises or falls linearly with the regressors. A bulge in the middle of x₁ is symmetric, so a straight line through û² against x₁ is flat. The full White test (<code>estat imtest, white</code>), which also uses x₁², would pick it up.</span>` : "");
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("h-cvRes"))) return;
    const { p, d, R, T } = this.last;
    let P = L.chart($("h-cvRes"), L.range([d.x1], 0.04), L.range([R.res], 0.08), { xlab: "x₁", ylab: "residual û", zeroY: true });
    L.dots(P, d.x1, R.res, css("--dot"), { alpha: 0.55 });
    L.curve(P, v => 1.96 * this.sdu(p, v), css("--long"), { dash: [6, 4], width: 2 });
    L.curve(P, v => -1.96 * this.sdu(p, v), css("--long"), { dash: [6, 4], width: 2 });
    const e2 = T.e2, line = L.ols([d.x1], e2);
    P = L.chart($("h-cvSq"), L.range([d.x1], 0.04), [0, Math.max(...e2) * 1.05], { xlab: "x₁", ylab: "û²" });
    L.dots(P, d.x1, e2, css("--dot"), { alpha: 0.55 });
    L.curve(P, v => line.b[0] + line.b[1] * v, css("--short"), { N: 2 });
    P = L.chart($("h-cvFit"), L.range([R.fit], 0.04), L.range([R.res], 0.08), { xlab: "fitted value ŷ", ylab: "residual û", zeroY: true });
    L.dots(P, R.fit, R.res, css("--dot"), { alpha: 0.55 });
    $("h-fitnote").innerHTML = "The standard first check (Stata's <code>rvfplot</code>): one plot that works with any number of regressors. A fan means the spread of u changes with ŷ." +
      (p.g !== 0 ? " Here the pattern is much fainter than against x₁: the variance depends on x₁, but ŷ is driven mostly by x₂, which moves three times as much. A clean residual-vs-fitted plot does not rule out heteroskedasticity, so also plot the residuals against each regressor." : "");
    // MC
    const cv = $("h-cvMC");
    if (!this.mc) { L.message(cv, "Press “Run 1,000 samples” to compare the true sampling spread of β̂₁ with the usual and robust standard errors."); $("h-bars").innerHTML = ""; $("h-mcstats").innerHTML = ""; return; }
    const mc = this.mc, sU = L.mean(mc.seU), sR = L.mean(mc.seR), bins = 40;
    const xr = L.range([mc.b], 0.05, [-1 - 3.5 * Math.max(sU, sR), -1 + 3.5 * Math.max(sU, sR)]), bw = (xr[1] - xr[0]) / bins;
    const npdf = s => v => Math.exp(-0.5 * ((v + 1) / s) ** 2) / (s * Math.sqrt(2 * Math.PI));
    const dens = L.histMax(mc.b, xr[0], xr[1], bins) / (mc.b.length * bw);
    P = L.chart(cv, xr, [0, Math.max(dens, npdf(sU)(-1), npdf(sR)(-1)) * 1.12], { xlab: "β̂₁", ylab: "density" });
    L.hist(P, mc.b, bins, css("--muted"), { scale: 1 / (mc.b.length * bw), alpha: 0.4 });
    L.curve(P, npdf(sU), css("--short"), { width: 2.5 });
    L.curve(P, npdf(sR), css("--long"), { width: 2.5 });
    L.vline(P, -1, css("--ink"), { width: 1.5, label: "true β₁ = −1" });
    const bar = (k, v, mark, col) => `<div class="bar"><span>${k}</span><span class="track"><span class="fill" style="width:${(100 * v).toFixed(1)}%;background:${col}"></span><span class="mark" style="left:${100 * mark}%"></span></span><span class="num">${pct(v)}</span></div>`;
    $("h-bars").innerHTML = bar("95% CI coverage, usual", mc.covU, 0.95, "var(--short)") + bar("95% CI coverage, robust", mc.covR, 0.95, "var(--long)") +
      bar("Breusch–Pagan rejects", mc.bp, 0.05, "var(--muted)");
    $("h-mcstats").innerHTML = stat("mean β̂₁ (true −1)", f(L.mean(mc.b))) + stat("true SD of β̂₁ across samples", f(L.sd(mc.b), 4)) +
      stat("average usual se(β̂₁)", f(L.mean(mc.seU), 4)) + stat("average robust se(β̂₁)", f(L.mean(mc.seR), 4)) +
      stat("rejects the true H₀: β₁ = −1, usual SE", pct(1 - mc.covU) + " (should be 5%)") + stat("rejects the true H₀: β₁ = −1, robust SE", pct(1 - mc.covR) + " (should be 5%)");
  },
  runMC() {
    const p = this.P(), N = 1000, b = [], seU = [], seR = []; let cu = 0, cr = 0, bp = 0, tc = null;
    for (let r = 0; r < N; r++) {
      const d = this.data(L.normals(this.seed + 4000 + r, p.n, 3), p, p.n), R = L.ols([d.x1, d.x2], d.y, { robust: true });
      if (tc === null) tc = L.tcrit(R.df, 0.05);
      b.push(R.b[1]); seU.push(R.se[1]); seR.push(R.seR[1]);
      if (Math.abs(R.b[1] + 1) <= tc * R.se[1]) cu++; if (Math.abs(R.b[1] + 1) <= tc * R.seR[1]) cr++;
      const e2 = R.res.map(v => v * v), aux = L.ols([d.x1, d.x2], e2); if (L.pChi(p.n * aux.r2, 2) < 0.05) bp++;
    }
    this.mc = { p, b, seU, seR, covU: cu / N, covR: cr / N, bp: bp / N };
  }
};
wire("het", het, ["h-shape-fan", "h-shape-mid", "h-g", "h-sig", "h-n"], "h");

// =====================================================================
// Dummy variables, interactions & the Chow test
// =====================================================================
const dum = {
  seed: 27182, Z: null, mc: null, last: null,
  A0: 20, B0: 2,                                   // group 0: y = 20 + 2·x
  P() { return { d0: num("d-d0"), d1: num("d-d1"), share: num("d-share"), sig: num("d-sig"), r: num("d-r"), n: num("d-n") }; },
  data(Z, p, n) {
    const n1 = Math.min(n - 4, Math.max(4, Math.round(p.share * n))), x = new Float64Array(n), D = new Float64Array(n), Dx = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      D[i] = i < n1 ? 1 : 0; x[i] = 10 + 2 * Z[0][i]; Dx[i] = D[i] * x[i];
      y[i] = this.A0 + this.B0 * x[i] + D[i] * (p.d0 + p.d1 * x[i]) + p.sig * (D[i] ? p.r : 1) * Z[1][i];
    }
    return { x, D, Dx, y, n1 };
  },
  stats(d) {
    const n = d.y.length, P = L.ols([d.x], d.y), B = L.ols([d.x, d.D], d.y), C = L.ols([d.x, d.D, d.Dx], d.y, { robust: true });
    const F = ((P.ssr - C.ssr) / 2) / (C.ssr / C.df), V = C.VR, b2 = C.b[2], b3 = C.b[3];
    const det = V[2][2] * V[3][3] - V[2][3] * V[3][2];
    const W = (b2 * b2 * V[3][3] - 2 * b2 * b3 * V[2][3] + b3 * b3 * V[2][2]) / det;   // Wald statistic for D = Dx = 0, robust
    return { n, P, B, C, F, pF: L.pF(F, 2, C.df), Fr: W / 2, pFr: L.pF(W / 2, 2, C.df) };
  },
  render() {
    const p = this.P(), a1 = this.A0 + p.d0, b1 = this.B0 + p.d1;
    $("d-d0o").textContent = f(p.d0, 1); $("d-d1o").textContent = f(p.d1, 1); $("d-shareo").textContent = pct(p.share); $("d-sigo").textContent = f(p.sig, 1); $("d-ro").textContent = f(p.r, 2);
    const same = p.d0 === 0 && p.d1 === 0;
    $("d-dgp").innerHTML = `True model: y = ${this.A0} + ${this.B0.toFixed(1)}·x + D·(<b>${f(p.d0, 1)}</b> ${sgn(p.d1)}·x) + u &nbsp;·&nbsp; group 0: y = ${this.A0} + ${this.B0.toFixed(1)}·x &nbsp;·&nbsp; group 1: y = ${f(a1, 1)} ${sgn(b1)}·x &nbsp;·&nbsp; x ~ N(10, 2²) in both groups &nbsp;·&nbsp; ${same ? "<b>no difference between groups</b>" : "<b>groups differ</b>"} &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b>${p.r !== 1 ? ` (group 1: <b>${f(p.sig * p.r, 1)}</b>)` : ""} &nbsp;·&nbsp; n = <b>${p.n}</b>`;
    const d = this.data(getZ(this, 2), p, p.n), S = this.stats(d), { P, B, C } = S;
    const i0 = [], i1 = []; for (let i = 0; i < p.n; i++) (d.D[i] ? i1 : i0).push(i);
    const sub = (ix, a) => Float64Array.from(ix, i => a[i]);
    const G0 = L.ols([sub(i0, d.x)], sub(i0, d.y)), G1 = L.ols([sub(i1, d.x)], sub(i1, d.y));
    const tc = L.tcrit(C.df, 0.05), Fc = L.Fcrit(2, C.df, 0.05), xb = L.mean(d.x);
    const gap = C.b[2] + C.b[3] * xb, gapSE = Math.sqrt(C.V[2][2] + xb * xb * C.V[3][3] + 2 * xb * C.V[2][3]), gapT = gap / gapSE, gapP = L.pT(gapT, C.df);
    this.last = { p, d, S, G0, G1, Fc, tc, xb };
    $("d-tab").innerHTML = L.regTable([
      { title: "Pooled: y on x", cls: "c-short", R: P, names: ["x"], missing: "·" },
      { title: "Parallel lines: + D", cls: "", R: B, names: ["x", "D"] },
      { title: "Interacted: + D, D·x", cls: "c-long", R: C, names: ["x", "D", "Dx"] }],
      [["x", "x"], ["D", "D (intercept shift)"], ["Dx", "D·x (slope shift)"], ["_cons", "constant"]],
      [["SSR", m => `<b>${f(m.R.ssr, 1)}</b>`], ["R²", m => f(m.R.r2, 4)], ["Adj. R²", m => f(m.R.adj, 4)], ["Root MSE (σ̂)", m => f(m.R.rmse, 3)]]);
    const ok = (u, v) => Math.abs(u - v) < 1e-6 * Math.max(1, Math.abs(u), Math.abs(v)) ? " ✓" : "";
    const row = (lab, sepv, intv, tru) => `<tr><td>${lab}</td><td>${f(sepv, 4)}</td><td>${f(intv, 4)}${ok(sepv, intv)}</td><td class="m">${tru}</td></tr>`;
    $("d-sep").innerHTML = `<thead><tr><th scope="col">Quantity</th><th scope="col" class="c-short">From the two separate regressions</th><th scope="col" class="c-long">From the interacted model</th><th scope="col">True value</th></tr></thead><tbody>` +
      row("constant (group 0)", G0.b[0], C.b[0], f(this.A0, 1)) + row("x slope (group 0)", G0.b[1], C.b[1], f(this.B0, 1)) +
      row("difference in constant: const₁ − const₀  =  coef on D", G1.b[0] - G0.b[0], C.b[2], f(p.d0, 1)) +
      row("difference in slope: slope₁ − slope₀  =  coef on D·x", G1.b[1] - G0.b[1], C.b[3], f(p.d1, 1)) +
      row("SSR₀ + SSR₁  =  SSR of the interacted model", G0.ssr + G1.ssr, C.ssr, "") + "</tbody>";
    const U = C.ssr, rej = S.F > Fc, rejR = S.Fr > Fc, tD = C.t[2], tDx = C.t[3], sD = Math.abs(tD) > tc, sDx = Math.abs(tDx) > tc;
    const note = rej && !sD && !sDx ? `<br><span class="l">Neither t-test finds a difference on its own, but jointly the two terms clearly matter.</span>` :
      rej && sDx && !sD ? `<br><span class="m">The slopes differ. The coefficient on D is a gap at x = 0, outside the data, so it need not be significant; the gap at the mean of x is the better summary of the level difference.</span>` : "";
    $("d-calc").innerHTML = `n₀ = ${i0.length}, n₁ = ${i1.length} &nbsp;·&nbsp; k = 2 coefficients per line<br>
      SSR pooled (restricted) = <span class="s">${f(P.ssr, 1)}</span> &nbsp;·&nbsp; SSR₀ + SSR₁ (unrestricted) = ${f(G0.ssr, 1)} + ${f(G1.ssr, 1)} = <span class="l">${f(U, 1)}</span><br>
      F = [(SSR<sub>pooled</sub> − (SSR₀ + SSR₁)) / k] / [(SSR₀ + SSR₁) / (n − 2k)] = [(${f(P.ssr, 1)} − ${f(U, 1)}) / 2] / [${f(U, 1)} / ${C.df}] = ${f((P.ssr - U) / 2, 1)} / ${f(U / C.df, 2)} = <span class="l">${f(S.F, 3)}</span><br>
      critical F(2, ${C.df}) at 5%: <span class="r">${f(Fc, 3)}</span> &nbsp;·&nbsp; p = ${fp(S.pF)} &nbsp; ${verdict(rej)}<br>
      <span class="m">Robust version (heteroskedasticity-robust Wald, <code>vce(robust)</code> then <code>test D Dx</code>): F = ${f(S.Fr, 3)}, p = ${fp(S.pFr)} ${verdict(rejR)}</span><br><br>
      Pieces (critical |t| = ${f(tc, 2)}):<br>
      D, intercept gap at x = 0: ${f(C.b[2], 3)}, t = ${f(tD, 2)}, p = ${fp(C.p[2])} ${verdict(sD)}<br>
      D·x, slope gap: ${f(C.b[3], 3)}, t = ${f(tDx, 2)}, p = ${fp(C.p[3])} ${verdict(sDx)}<br>
      gap between the lines at the mean of x (x̄ = ${f(xb, 2)}): ${f(gap, 3)}, t = ${f(gapT, 2)}, p = ${fp(gapP)} ${verdict(Math.abs(gapT) > tc)}${note}`;
    const sb = (k, v) => `${k}`;
    $("d-stata").textContent = [". gen Dx = D*x", ". regress y x if D==0", "", L.stataOut(G0, "y", ["x"]), "", ". regress y x if D==1", "", L.stataOut(G1, "y", ["x"]), "",
      ". regress y x                    // pooled: SSR = " + f(P.ssr, 1), ". regress y x D Dx                // interacted", "", L.stataOut(C, "y", ["x", "D", "Dx"]), "",
      `. test D Dx                       // Chow test: F(2, ${C.df}) = ${f(S.F, 2)}, Prob > F = ${pS(S.pF)}`, "",
      ". * the same test by hand from the three SSRs", ". quietly regress y x", ". scalar ssr_p = e(rss)", ". quietly regress y x if D==0", ". scalar ssr_0 = e(rss)", ". quietly regress y x if D==1", ". scalar ssr_1 = e(rss)",
      `. display ((ssr_p - ssr_0 - ssr_1)/2) / ((ssr_0 + ssr_1)/(_N - 4))     // ${f(S.F, 3)}`, "",
      ". * factor-variable notation: one line, same model", ". regress y c.x##i.D", "",
      ". * if the group variances may differ", ". regress y x D Dx, vce(robust)", `. test D Dx                       // robust: F(2, ${C.df}) = ${f(S.Fr, 2)}, Prob > F = ${pS(S.pFr)}`].join("\n");
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("d-cvS"))) return;
    const { p, d, S, G0, G1, Fc } = this.last, c0 = css("--long"), c1 = css("--short");
    let P = L.chart($("d-cvS"), L.range([d.x], 0.04), L.range([d.y], 0.08), { xlab: "x", ylab: "y" });
    L.dots(P, d.x, d.y, i => d.D[i] ? c1 : c0, { alpha: 0.6 });
    L.curve(P, v => S.P.b[0] + S.P.b[1] * v, css("--ink"), { dash: [6, 4], width: 2, N: 2 });
    L.curve(P, v => G0.b[0] + G0.b[1] * v, c0, { width: 2.5, N: 2 });
    L.curve(P, v => G1.b[0] + G1.b[1] * v, c1, { width: 2.5, N: 2 });
    const df = S.C.df, fmax = Math.max(6, Fc * 1.8, Math.min(S.F * 1.15, 40)), fpdf = x => L.Fpdf(Math.max(x, 1e-6), 2, df);
    P = L.chart($("d-cvF"), [0, fmax], [0, 1.1], { xlab: `F under H₀ (2, ${df})`, ylab: "density" });
    L.area(P, fpdf, Fc, fmax, L.alpha(css("--reject"), 0.35)); L.curve(P, fpdf, css("--ink"), { width: 2 });
    L.vline(P, Fc, css("--reject"), { width: 1.2, dash: [3, 3], label: "critical " + f(Fc, 2), row: 1 });
    if (S.F <= fmax) L.vline(P, S.F, c0, { width: 2.5, label: "F = " + f(S.F, 2) });
    else L.label(P, `F = ${f(S.F, 1)} (off the chart →)`, P.w - P.m.r, P.m.t + 2, c0, "right");
    const cv = $("d-cvMC");
    if (!this.mc) { L.message(cv, "Press “Run 1,000 samples” to see how often the Chow test rejects."); $("d-bars").innerHTML = ""; $("d-mcstats").innerHTML = ""; return; }
    const mc = this.mc, mdf = mc.df, q = mc.F.slice().sort((a, b) => a - b), top = Math.max(mc.Fc * 2.2, q[Math.floor(0.99 * q.length)] * 1.05), bins = 40;
    const bw = top / bins, fd = x => L.Fpdf(Math.max(x, 1e-6), 2, mdf), dens = L.histMax(mc.F, 0, top, bins) / (mc.F.length * bw);
    P = L.chart(cv, [0, top], [0, Math.max(dens, 1) * 1.12], { xlab: "Chow F", ylab: "density" });
    L.hist(P, mc.F, bins, css("--muted"), { scale: 1 / (mc.F.length * bw), alpha: 0.45 });
    L.curve(P, fd, css("--ink"), { width: 2.5 });
    L.vline(P, mc.Fc, css("--reject"), { width: 1.5, dash: [4, 3], label: "5% critical " + f(mc.Fc, 2) });
    const nullTrue = mc.p.d0 === 0 && mc.p.d1 === 0, bar = (k, v, col) => `<div class="bar"><span>${k}</span><span class="track"><span class="fill" style="width:${(100 * v).toFixed(1)}%;background:${col}"></span>${nullTrue ? `<span class="mark" style="left:5%"></span>` : ""}</span><span class="num">${pct(v)}</span></div>`;
    $("d-bars").innerHTML = bar("Chow F rejects", mc.rF, "var(--long)") + bar("Robust Chow rejects", mc.rFr, "var(--muted)") + bar("t on D rejects", mc.rD, "var(--short)") + bar("t on D·x rejects", mc.rDx, "var(--short)");
    $("d-mcstats").innerHTML = (nullTrue ? stat("the groups truly share one line", "rejections are false positives: size (should be 5%)") : stat("the groups truly differ", "rejection rate is the power of each test")) +
      stat("Chow F rejects", pct(mc.rF)) + stat("robust Chow rejects", pct(mc.rFr)) + stat("mean of the F statistics", f(L.mean(mc.F), 2) + (nullTrue ? ` (F(2, ${mdf}) has mean ${f(mdf / (mdf - 2), 2)})` : ""));
  },
  runMC() {
    const p = this.P(), N = 1000, F = []; let rF = 0, rFr = 0, rD = 0, rDx = 0, Fc = null, tc = null, df = 0;
    this.runs = (this.runs || 0) + 1;
    for (let r = 0; r < N; r++) {
      const S = this.stats(this.data(L.normals(this.seed + 9000 + 1000 * this.runs + r, p.n, 2), p, p.n)), C = S.C;
      if (Fc === null) { df = C.df; Fc = L.Fcrit(2, df, 0.05); tc = L.tcrit(df, 0.05); }
      F.push(S.F); rF += S.F > Fc; rFr += S.Fr > Fc; rD += Math.abs(C.t[2]) > tc; rDx += Math.abs(C.t[3]) > tc;
    }
    this.mc = { p, F, df, Fc, rF: rF / N, rFr: rFr / N, rD: rD / N, rDx: rDx / N };
  }
};
wire("dum", dum, ["d-d0", "d-d1", "d-share", "d-sig", "d-r", "d-n"], "d");


// =====================================================================
// Binary outcomes: the linear probability model and logit
// =====================================================================
const bin = {
  seed: 50505, Z: null, U: null, useed: null, mc: null, last: null,
  P() { return { g1: num("b-g1"), g2: num("b-g2"), base: num("b-base"), n: num("b-n") }; },
  g0(p) { return Math.log(p.base / (1 - p.base)) - p.g1 * 10 - p.g2 * 0.5; },
  unif() { if (this.useed !== this.seed) { this.useed = this.seed; this.U = L.uniforms(this.seed ^ 0x5bf03635, L.MAXN, 2); } return this.U; },
  data(Z, Uu, p, n) {
    const g0 = this.g0(p), x = new Float64Array(n), D = new Float64Array(n), y = new Float64Array(n), pr = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      x[i] = 10 + 2 * Z[0][i]; D[i] = Z[1][i] > 0 ? 1 : 0;
      pr[i] = 1 / (1 + Math.exp(-(g0 + p.g1 * x[i] + p.g2 * D[i])));
      y[i] = Uu[0][i] < pr[i] ? 1 : 0;
    }
    return { x, D, y, pr };
  },
  trueAME(p) {                                   // E[λ(index)]·γ₁ over x ~ N(10, 2²) and D ~ Bernoulli(0.5)
    const g0 = this.g0(p); let s = 0, w = 0, M = 400;
    for (let i = 0; i < M; i++) {
      const z = -5 + 10 * (i + 0.5) / M, ph = Math.exp(-z * z / 2);
      for (const d of [0, 1]) { const v = g0 + p.g1 * (10 + 2 * z) + p.g2 * d, q = 1 / (1 + Math.exp(-v)); s += ph * q * (1 - q) * 0.5; }
      w += ph;
    }
    return p.g1 * s / w;
  },
  fitBoth(d) {
    const R = L.ols([d.x, d.D], d.y, { robust: true }), M = L.logit([d.x, d.D], d.y, { binary: [false, true] });
    return { R, M };
  },
  render() {
    const p = this.P(), g0 = this.g0(p);
    $("b-g1o").textContent = f(p.g1, 2); $("b-g2o").textContent = f(p.g2, 1); $("b-baseo").textContent = pct(p.base);
    $("b-dgp").innerHTML = `True model: P(y = 1 | x, D) = Λ(<b>${f(g0, 2)}</b> ${sgn(p.g1, 2)}·x ${sgn(p.g2, 1)}·D) &nbsp;·&nbsp; Λ(z) = e<sup>z</sup>/(1 + e<sup>z</sup>) &nbsp;·&nbsp; x ~ N(10, 2²) &nbsp;·&nbsp; D = 1 for half the sample &nbsp;·&nbsp; average P(y = 1) = <b>${pct(p.base)}</b> &nbsp;·&nbsp; n = <b>${p.n}</b>`;
    const d = this.data(getZ(this, 2), this.unif(), p, p.n), { R, M } = this.fitBoth(d);
    const share = L.mean(d.y), ame = this.trueAME(p);
    if (!R || !M) {
      $("b-tab").innerHTML = ""; $("b-stats").innerHTML = "";
      $("b-calc").innerHTML = `<span class="r">Logit cannot be estimated for this sample.</span> With only ${Math.round(share * p.n)} observations at y = 1, the two groups can be separated perfectly by a straight line, and the maximum likelihood estimates run off to infinity. Stata would drop observations and report “outcome does not vary”. Raise n or move the share of y = 1 towards the middle.`;
      $("b-stata").textContent = ""; this.last = null; L.message($("b-cvFit"), "No logit fit for this sample."); return;
    }
    const Db = L.mean(d.D), lp = v => R.b[0] + R.b[1] * v + R.b[2] * Db, lg = v => 1 / (1 + Math.exp(-(M.b[0] + M.b[1] * v + M.b[2] * Db))), tr = v => 1 / (1 + Math.exp(-(g0 + p.g1 * v + p.g2 * Db)));
    let lo = 0, hi = 0, mn = 2, mx = -1; for (let i = 0; i < p.n; i++) { const q = R.fit[i]; if (q < 0) lo++; if (q > 1) hi++; mn = Math.min(mn, q); mx = Math.max(mx, q); }
    let hitL = 0; for (let i = 0; i < p.n; i++) hitL += (R.fit[i] >= 0.5 ? 1 : 0) === d.y[i] ? 1 : 0; hitL /= p.n;
    const mem = p.n && (() => { const v = M.b[0] + M.b[1] * L.mean(d.x) + M.b[2] * Db, q = 1 / (1 + Math.exp(-v)); return M.b[1] * q * (1 - q); })();
    this.last = { p, d, R, M, lp, lg, tr, ame, Db };
    const asR = (b, se, z, pv, n) => ({ b, se, t: z, p: pv, n });
    $("b-tab").className = "tight";
    $("b-tab").innerHTML = L.regTable([
      { title: "LPM, usual se", cls: "c-short", R, names: ["x", "D"], fit: f(R.r2, 4), hit: pct(hitL), rng: `${f(mn, 3)} to ${f(mx, 3)}` },
      { title: "LPM, robust se", cls: "c-short", R, names: ["x", "D"], robust: true, fit: f(R.r2, 4), hit: pct(hitL), rng: `${f(mn, 3)} to ${f(mx, 3)}` },
      { title: "Logit (log-odds)", cls: "c-long", tlab: "z", R: asR(M.b, M.se, M.z, M.p, M.n), names: ["x", "D"], fit: f(M.r2p, 4) + " (pseudo)", hit: pct(M.hit), rng: `${f(Math.min(...M.fit), 3)} to ${f(Math.max(...M.fit), 3)}` },
      { title: "Logit AME", cls: "c-long", tlab: "z", nocons: true, R: asR([NaN, ...M.ame], [NaN, ...M.ameSE], [NaN, ...M.ameZ], [NaN, ...M.ameP], M.n), names: ["x", "D"], fit: "·", hit: "·", rng: "·" }],
      [["x", "x"], ["D", "D"], ["_cons", "constant"]],
      [["R² / pseudo R²", m => m.fit], ["Correctly predicted", m => m.hit], ["Range of fitted p̂", m => m.rng], ["Observations", m => m.R.n]]);
    $("b-stats").innerHTML = stat("share with y = 1", pct(share)) + stat("LPM p̂ below 0", `${lo} of ${p.n}`) + stat("LPM p̂ above 1", `${hi} of ${p.n}`) +
      stat("LPM slope on x", f(R.b[1], 4)) + stat("logit AME of x", f(M.ame[0], 4)) + stat("true average marginal effect", f(ame, 4));
    $("b-fitnote").innerHTML = `Points are the data: y is 0 or 1 and nothing in between (jittered a little so they do not overlap). Both curves are drawn at D = ${f(Db, 2)}, the sample average. ` +
      (lo + hi > 0 ? `<span class="r">${lo + hi} of the LPM's fitted probabilities fall outside [0, 1]</span> — the line crosses the dashed boundary inside the range of the data.` : `Here the LPM happens to stay inside [0, 1] over the data, so its main practical problem does not bite.`);
    $("b-calc").innerHTML = `<b>LPM</b>: p̂ = ${f(R.b[0], 3)} ${sgn(R.b[1], 4)}·x ${sgn(R.b[2], 3)}·D<br>
      β̂₁ = <span class="s">${f(R.b[1], 4)}</span> → one more unit of x raises P(y = 1) by about ${f(100 * R.b[1], 2)} percentage points, the same at every x.<br>
      robust se = ${f(R.seR[1], 4)} vs usual se = ${f(R.se[1], 4)} <span class="m">(ratio ${f(R.seR[1] / R.se[1], 2)})</span><br><br>
      <b>Logit</b>: γ̂₁ = <span class="l">${f(M.b[1], 4)}</span> in log-odds, which is not a probability effect.<br>
      odds ratio e<sup>γ̂₁</sup> = ${f(Math.exp(M.b[1]), 4)} <span class="m">→ one more unit of x multiplies the odds of y = 1 by ${f(Math.exp(M.b[1]), 3)}</span><br>
      average marginal effect = <span class="l">${f(M.ame[0], 4)}</span> (se ${f(M.ameSE[0], 4)}) &nbsp;·&nbsp; effect at the mean = ${f(mem, 4)}<br>
      rule of thumb γ̂₁/4 = ${f(M.b[1] / 4, 4)} <span class="m">(the largest the logit effect can be, reached at p̂ = 0.5)</span><br><br>
      <b>Side by side</b>: LPM slope ${f(R.b[1], 4)} vs logit AME ${f(M.ame[0], 4)} <span class="m">(difference ${f(R.b[1] - M.ame[0], 4)}; true value ${f(ame, 4)})</span><br>
      effect of D: LPM ${f(R.b[2], 4)} vs logit AME ${f(M.ame[1], 4)} <span class="m">(for a dummy the logit AME is a discrete change, from D = 0 to D = 1)</span>`;
    $("b-stata").textContent = [". regress y x D, vce(robust)", "", L.stataOut(R, "y", ["x", "D"], 0.95, true), "",
      ". predict phat, xb", `. count if phat < 0 | phat > 1    // ${lo + hi}`, "",
      ". logit y x i.D", "", L.logitOut(M, "y", ["x", "D"]), "",
      ". margins, dydx(*)", "", L.marginsOut(M, ["x", "D"]), "",
      `. logit y x i.D, or               // odds ratio on x = ${f(Math.exp(M.b[1]), 4)}`,
      `. estat classification            // correctly classified = ${pct(M.hit)}`,
      ". margins, at(x = (6 (2) 14))     // predicted probabilities across x",
      ". * probit is the same idea with the normal cdf: probit y x i.D"].join("\n");
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("b-cvFit"))) return;
    const { p, d, R, M, lp, lg, tr, ame, Db } = this.last, cs = css("--short"), cl = css("--long");
    const xr = L.range([d.x], 0.04), U = this.unif();
    let P = L.chart($("b-cvFit"), xr, [Math.min(-0.18, lp(xr[0]), lp(xr[1])), Math.max(1.18, lp(xr[0]), lp(xr[1]))], { xlab: "x", ylab: "y   /   P(y = 1)" });
    L.curve(P, () => 0, css("--muted"), { dash: [3, 3], width: 1, N: 2 }); L.curve(P, () => 1, css("--muted"), { dash: [3, 3], width: 1, N: 2 });
    L.dots(P, d.x, Array.from(d.y, (v, i) => v + (U[1][i] - 0.5) * 0.1), css("--dot"), { alpha: 0.5 });
    L.curve(P, tr, css("--ink"), { dash: [6, 4], width: 2 });
    L.curve(P, lp, cs, { width: 2.5, N: 2 }); L.curve(P, lg, cl, { width: 2.5 });
    // observed shares by bin
    const B = 10, lo = xr[0], bw = (xr[1] - xr[0]) / B, cnt = new Array(B).fill(0), sum = new Array(B).fill(0);
    for (let i = 0; i < p.n; i++) { const k = Math.max(0, Math.min(B - 1, Math.floor((d.x[i] - lo) / bw))); cnt[k]++; sum[k] += d.y[i]; }
    const bx = [], by = []; for (let k = 0; k < B; k++) if (cnt[k] > 0) { bx.push(lo + (k + 0.5) * bw); by.push(sum[k] / cnt[k]); }
    P = L.chart($("b-cvBin"), xr, [-0.05, 1.05], { xlab: "x", ylab: "share with y = 1" });
    L.curve(P, lp, cs, { width: 2, N: 2 }); L.curve(P, lg, cl, { width: 2 });
    L.dots(P, bx, by, css("--dot"), { alpha: 0.95, r: 5 });
    // marginal effect of x
    const me = v => { const q = lg(v); return M.b[1] * q * (1 - q); };
    const vals = [me(xr[0]), me(xr[1]), me((xr[0] + xr[1]) / 2), R.b[1], M.ame[0], 0];
    P = L.chart($("b-cvME"), xr, [Math.min(...vals) - 0.01, Math.max(...vals) + 0.01], { xlab: "x", ylab: "∂P(y = 1)/∂x", zeroY: true });
    L.curve(P, me, cl, { width: 2.5 });
    L.curve(P, () => R.b[1], cs, { width: 2.5, N: 2 });
    L.curve(P, () => M.ame[0], cl, { dash: [6, 4], width: 1.8, N: 2 });
    // repeated samples
    const cv = $("b-cvMC");
    if (!this.mc) { L.message(cv, "Press “Run 500 samples” to compare the LPM slope with the logit average marginal effect across samples."); $("b-mcstats").innerHTML = ""; return; }
    const mc = this.mc, all = mc.lpm.concat(mc.ame), xr2 = L.range([all], 0.06, [mc.true0 - 1e-9, mc.true0 + 1e-9]), bins = 36, bw2 = (xr2[1] - xr2[0]) / bins;
    const h1 = L.histMax(mc.lpm, xr2[0], xr2[1], bins), h2 = L.histMax(mc.ame, xr2[0], xr2[1], bins);
    P = L.chart(cv, xr2, [0, Math.max(h1, h2) / (mc.lpm.length * bw2) * 1.12], { xlab: "estimated average effect of x on P(y = 1)", ylab: "density" });
    L.hist(P, mc.lpm, bins, css("--short"), { scale: 1 / (mc.lpm.length * bw2), alpha: 0.45 });
    L.hist(P, mc.ame, bins, css("--long"), { scale: 1 / (mc.ame.length * bw2), alpha: 0.45 });
    L.vline(P, mc.true0, css("--ink"), { width: 2, label: "true AME = " + f(mc.true0, 4) });
    $("b-mcstats").innerHTML = stat("true average marginal effect", f(mc.true0, 4)) +
      stat("mean LPM slope", f(L.mean(mc.lpm), 4) + ` (off by ${f(L.mean(mc.lpm) - mc.true0, 4)})`) +
      stat("mean logit AME", f(L.mean(mc.ame), 4) + ` (off by ${f(L.mean(mc.ame) - mc.true0, 4)})`) +
      stat("SD of the LPM slope", f(L.sd(mc.lpm), 4)) + stat("SD of the logit AME", f(L.sd(mc.ame), 4)) +
      (mc.fail ? stat("samples where logit failed", `${mc.fail} of ${mc.fail + mc.ame.length}`) : "");
  },
  runMC() {
    const p = this.P(), N = 500, lpm = [], ame = []; let fail = 0;
    this.runs = (this.runs || 0) + 1;
    for (let r = 0; r < N; r++) {
      const s = this.seed + 6100 + 1000 * this.runs + r;
      const d = this.data(L.normals(s, p.n, 2), L.uniforms(s ^ 0x5bf03635, p.n, 1), p, p.n);
      const R = L.ols([d.x, d.D], d.y), M = L.logit([d.x, d.D], d.y, { binary: [false, true] });
      if (!R || !M) { fail++; continue; }
      lpm.push(R.b[1]); ame.push(M.ame[0]);
    }
    this.mc = { p, lpm, ame, fail, true0: this.trueAME(p) };
  }
};
wire("bin", bin, ["b-g1", "b-g2", "b-base", "b-n"], "b");

// =====================================================================
// Time series: trends, tsset and spurious regression
// =====================================================================
const ts = {
  seed: 19171, Z: null, mc: null, last: null,
  P() { return { mode: $("t-m-rw").checked ? "rw" : $("t-m-wn").checked ? "wn" : "trend", by: num("t-by"), bx: num("t-bx"), sig: num("t-sig"), n: num("t-n") }; },
  lag(T) { return Math.max(1, Math.floor(4 * Math.pow(T / 100, 2 / 9))); },   // the usual rule of thumb for Newey-West
  data(Z, p, T) {
    const y = new Float64Array(T), x = new Float64Array(T), t = new Float64Array(T);
    let ya = 100, xa = 50;
    for (let i = 0; i < T; i++) {
      t[i] = i + 1;
      if (p.mode === "rw") { ya += p.by + p.sig * Z[0][i]; xa += p.bx + p.sig * Z[1][i]; y[i] = ya; x[i] = xa; }
      else if (p.mode === "wn") { y[i] = 100 + p.sig * Z[0][i]; x[i] = 50 + p.sig * Z[1][i]; }
      else { y[i] = 100 + p.by * t[i] + p.sig * Z[0][i]; x[i] = 50 + p.bx * t[i] + p.sig * Z[1][i]; }
    }
    return { y, x, t };
  },
  diff(a) { const o = new Float64Array(a.length - 1); for (let i = 1; i < a.length; i++) o[i - 1] = a[i] - a[i - 1]; return o; },
  stats(d, p) {
    const T = d.y.length, Lg = this.lag(T);
    const lev = L.ols([d.x], d.y, { hac: Lg }), trd = L.ols([d.x, d.t], d.y), dif = L.ols([this.diff(d.x)], this.diff(d.y));
    const Ty = L.ols([d.t], d.y), Tx = L.ols([d.t], d.x);
    const u = lev.res, u0 = u.slice(0, T - 1), u1 = u.slice(1);
    const ar = L.ols([u0], u1);
    let dw = 0, s0 = 0; for (let i = 0; i < T; i++) { if (i) dw += (u[i] - u[i - 1]) ** 2; s0 += u[i] * u[i]; }
    const dy = this.diff(d.y), df = L.ols([d.y.slice(0, T - 1)], dy);          // Dickey-Fuller: Δy on lagged y
    return { T, Lg, lev, trd, dif, Ty, Tx, ar, dw: dw / s0, df };
  },
  render() {
    const p = this.P();
    $("t-byo").textContent = f(p.by, 2); $("t-bxo").textContent = f(p.bx, 2); $("t-sigo").textContent = f(p.sig, 1);
    const desc = p.mode === "rw" ? `y<sub>t</sub> = y<sub>t−1</sub> + <b>${f(p.by, 2)}</b> + e<sub>t</sub> &nbsp;·&nbsp; x<sub>t</sub> = x<sub>t−1</sub> + <b>${f(p.bx, 2)}</b> + v<sub>t</sub> &nbsp;·&nbsp; <b>random walks with drift</b>`
      : p.mode === "wn" ? `y<sub>t</sub> = 100 + e<sub>t</sub> &nbsp;·&nbsp; x<sub>t</sub> = 50 + v<sub>t</sub> &nbsp;·&nbsp; <b>stationary, no trend</b>`
      : `y<sub>t</sub> = 100 + <b>${f(p.by, 2)}</b>·t + e<sub>t</sub> &nbsp;·&nbsp; x<sub>t</sub> = 50 + <b>${f(p.bx, 2)}</b>·t + v<sub>t</sub> &nbsp;·&nbsp; <b>trend plus noise</b>`;
    $("t-dgp").innerHTML = `${desc} &nbsp;·&nbsp; e and v are independent: <b>x has no effect on y</b> &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b> &nbsp;·&nbsp; T = <b>${p.n}</b>`;
    const d = this.data(getZ(this, 2), p, p.n), S = this.stats(d, p);
    this.last = { p, d, S };
    const tcL = L.tcrit(S.lev.df, 0.05);
    const nw = `${f(S.lev.seH[1], 4)}  <span class="m">(t = ${f(S.lev.tH[1], 2)})</span>`;
    $("t-tab").innerHTML = L.regTable([
      { title: "Levels: y on x", cls: "c-short", R: S.lev, names: ["x"], nw },
      { title: "With a trend: y on x, t", cls: "", R: S.trd, names: ["x", "t"], nw: "·" },
      { title: "Differences: Δy on Δx", cls: "c-long", R: S.dif, names: ["dx"], nw: "·" }],
      [["x", "x"], ["t", "t (time trend)"], ["dx", "Δx"], ["_cons", "constant"]],
      [["R²", m => f(m.R.r2, 4)], ["Root MSE (σ̂)", m => f(m.R.rmse, 3)], ["Observations", m => m.R.n], [`Newey–West se on x, lag ${S.Lg}`, m => m.nw]]);
    const sigY = Math.abs(S.Ty.t[1]) > L.tcrit(S.Ty.df, 0.05), sigX = Math.abs(S.Tx.t[1]) > L.tcrit(S.Tx.df, 0.05);
    const sigLev = Math.abs(S.lev.t[1]) > tcL, sigTrd = Math.abs(S.trd.t[1]) > L.tcrit(S.trd.df, 0.05), sigDif = Math.abs(S.dif.t[1]) > L.tcrit(S.dif.df, 0.05);
    const sigAR = Math.abs(S.ar.t[1]) > L.tcrit(S.ar.df, 0.05), dfRej = S.df.t[1] < -2.86;
    $("t-calc").innerHTML = `<b>Is there a trend?</b> Regress each series on t.<br>
      y on t: coefficient ${f(S.Ty.b[1], 4)}, t = <span class="${sigY ? "l" : "m"}">${f(S.Ty.t[1], 2)}</span>, p = ${fp(S.Ty.p[1])} ${verdict(sigY)} <span class="m">(H₀: no trend in y)</span><br>
      x on t: coefficient ${f(S.Tx.b[1], 4)}, t = <span class="${sigX ? "l" : "m"}">${f(S.Tx.t[1], 2)}</span>, p = ${fp(S.Tx.p[1])} ${verdict(sigX)}<br>
      ${sigY && sigX ? `<span class="s">Both series trend, so they move together whether or not they are related.</span>` : `<span class="m">At most one series trends here, so a shared trend cannot be driving the regression.</span>`}<br><br>
      <b>The regression of y on x</b> (true coefficient: 0)<br>
      levels: β̂ = ${f(S.lev.b[1], 4)}, t = <span class="${sigLev ? "r" : "l"}">${f(S.lev.t[1], 2)}</span>, R² = ${f(S.lev.r2, 4)} ${verdict(sigLev)}<br>
      with a trend: β̂ = ${f(S.trd.b[1], 4)}, t = <span class="${sigTrd ? "r" : "l"}">${f(S.trd.t[1], 2)}</span> ${verdict(sigTrd)}<br>
      first differences: β̂ = ${f(S.dif.b[1], 4)}, t = <span class="${sigDif ? "r" : "l"}">${f(S.dif.t[1], 2)}</span> ${verdict(sigDif)}<br>
      <span class="m">Every rejection here is a false positive: x does not belong in the model at all.</span><br><br>
      <b>Serial correlation in the residuals of the levels regression</b><br>
      û<sub>t</sub> on û<sub>t−1</sub>: ρ̂ = <span class="${sigAR ? "s" : "l"}">${f(S.ar.b[1], 4)}</span>, t = ${f(S.ar.t[1], 2)}, p = ${fp(S.ar.p[1])} ${verdict(sigAR)} <span class="m">(H₀: no serial correlation)</span><br>
      Durbin–Watson = ${f(S.dw, 3)} <span class="m">≈ 2(1 − ρ̂) = ${f(2 * (1 - S.ar.b[1]), 3)}; 2 means none, near 0 means strong positive</span><br>
      Newey–West se on x = ${f(S.lev.seH[1], 4)} vs usual ${f(S.lev.se[1], 4)} <span class="m">(ratio ${f(S.lev.seH[1] / S.lev.se[1], 2)})</span><br><br>
      <b>Unit root check on y</b> (Dickey–Fuller: regress Δy<sub>t</sub> on y<sub>t−1</sub>)<br>
      t = <span class="${dfRej ? "l" : "s"}">${f(S.df.t[1], 2)}</span> vs the Dickey–Fuller 5% critical value <span class="r">−2.86</span> ${verdict(dfRej)} <span class="m">(H₀: y has a unit root. This statistic does <b>not</b> use the usual t table.)</span>`;
    $("t-stata").textContent = [". gen t = _n", ". tsset t", ". tsline y x", "",
      `. regress y t                    // trend in y: t = ${f(S.Ty.t[1], 2)}, p = ${pS(S.Ty.p[1])}`,
      `. regress x t                    // trend in x: t = ${f(S.Tx.t[1], 2)}, p = ${pS(S.Tx.p[1])}`, "",
      ". regress y x                    // levels", "", L.stataOut(S.lev, "y", ["x"]), "",
      ". regress y x t                  // adding a linear time trend", "", L.stataOut(S.trd, "y", ["x", "t"]), "",
      ". regress D.y D.x                // first differences", "", L.stataOut(S.dif, "D.y", ["D.x"]), "",
      ". predict uhat, residuals",
      `. regress uhat L.uhat            // AR(1) test: rho-hat = ${f(S.ar.b[1], 4)}, t = ${f(S.ar.t[1], 2)}`,
      `. estat dwatson                  // Durbin-Watson = ${f(S.dw, 4)}`, "",
      `. newey y x, lag(${S.Lg})               // se on x = ${f(S.lev.seH[1], 4)} vs ${f(S.lev.se[1], 4)}`,
      `. dfuller y                      // Z(t) = ${f(S.df.t[1], 2)}, 5% critical value -2.86`,
      ". * seasonality, if the data are monthly or quarterly:",
      ". * reg y x i.month"].join("\n");
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("t-cvY"))) return;
    const { p, d, S } = this.last, cl = css("--long"), cs = css("--short"), T = p.n;
    const strip = (cv, v, col, lab, Tr) => {
      const P = L.chart(cv, [1, T], L.range([v], 0.1), { xlab: "t", ylab: lab, nx: 6, ny: 4 });
      L.line(P, d.t, v, col, { width: 1.8 });
      L.curve(P, w => Tr.b[0] + Tr.b[1] * w, css("--ink"), { dash: [6, 4], width: 1.5, N: 2 });
    };
    strip($("t-cvY"), d.y, cl, "y", S.Ty); strip($("t-cvX"), d.x, cs, "x", S.Tx);
    let P = L.chart($("t-cvS"), L.range([d.x], 0.05), L.range([d.y], 0.08), { xlab: "x", ylab: "y" });
    L.dots(P, d.x, d.y, i => L.mix(css("--seq-lo"), css("--seq-hi"), i / (T - 1)), { alpha: 0.85 });
    L.curve(P, v => S.lev.b[0] + S.lev.b[1] * v, css("--ink"), { width: 2, N: 2 });
    P = L.chart($("t-cvR"), [1, T], L.range([S.lev.res], 0.1), { xlab: "t", ylab: "residual û", zeroY: true, nx: 6 });
    L.line(P, d.t, S.lev.res, css("--muted"), { width: 1.8 });
    const cv = $("t-cvMC");
    if (!this.mc) { L.message(cv, "Press “Run 500 samples” to see how often each specification finds an effect that is not there."); $("t-bars").innerHTML = ""; $("t-mcstats").innerHTML = ""; return; }
    const mc = this.mc, srt = mc.lev.map(Math.abs).sort((a, b) => a - b);
    const lim = Math.min(Math.max(6, srt[Math.floor(0.98 * srt.length)]), 20);
    const bins = 48, bw = 2 * lim / bins, N = mc.lev.length;
    const step = (vals, col, fill) => {
      const c = new Array(bins).fill(0); let out = 0;
      for (const v of vals) { const i = Math.floor((v + lim) / bw); if (i >= 0 && i < bins) c[i]++; else out++; }
      const xs = [], ys = [];
      c.forEach((k, i) => { xs.push(-lim + i * bw, -lim + (i + 1) * bw); ys.push(k / (N * bw), k / (N * bw)); });
      if (fill) L.hist(P, vals, bins, col, { scale: 1 / (N * bw), alpha: 0.35 });
      L.line(P, xs, ys, col, { width: 2 });
      return out;
    };
    const peak = Math.max(...[mc.lev, mc.trd, mc.dif].map(v => L.histMax(v, -lim, lim, bins) / (N * bw)));
    P = L.chart(cv, [-lim, lim], [0, peak * 1.12], { xlab: "t-statistic on x (true effect: zero)", ylab: "density" });
    const off = step(mc.lev, cs, true) + step(mc.trd, cl, false) + step(mc.dif, css("--ink"), false);
    L.vline(P, -1.96, css("--reject"), { width: 1.2, dash: [4, 3] }); L.vline(P, 1.96, css("--reject"), { width: 1.2, dash: [4, 3], label: "±1.96" });
    if (off) L.label(P, `${off} t-statistics are off the chart`, P.w - P.m.r, P.m.t + 2, css("--muted"), "right");
    const bar = (k, v, col) => `<div class="bar"><span>${k}</span><span class="track"><span class="fill" style="width:${(100 * v).toFixed(1)}%;background:${col}"></span><span class="mark" style="left:5%"></span></span><span class="num">${pct(v)}</span></div>`;
    $("t-bars").innerHTML = bar("levels: y on x", mc.rLev, "var(--short)") + bar("with a time trend: y on x, t", mc.rTrd, "var(--long)") + bar("first differences: Δy on Δx", mc.rDif, "var(--ink)");
    $("t-mcstats").innerHTML = stat("false positives, levels", pct(mc.rLev) + " (should be 5%)") + stat("false positives, with a trend", pct(mc.rTrd)) +
      stat("false positives, differences", pct(mc.rDif)) + stat("average R², levels", f(mc.r2, 3)) + stat("average Durbin–Watson, levels", f(mc.dw, 3)) +
      stat("average |t| on x, levels", f(mc.at, 2));
  },
  runMC() {
    const p = this.P(), N = 500, lev = [], trd = [], dif = []; let rL = 0, rT = 0, rD = 0, r2 = 0, dw = 0, at = 0;
    this.runs = (this.runs || 0) + 1;
    for (let r = 0; r < N; r++) {
      const S = this.stats(this.data(L.normals(this.seed + 8200 + 1000 * this.runs + r, p.n, 2), p, p.n), p);
      const c1 = L.tcrit(S.lev.df, 0.05), c2 = L.tcrit(S.trd.df, 0.05), c3 = L.tcrit(S.dif.df, 0.05);
      lev.push(S.lev.t[1]); trd.push(S.trd.t[1]); dif.push(S.dif.t[1]);
      rL += Math.abs(S.lev.t[1]) > c1; rT += Math.abs(S.trd.t[1]) > c2; rD += Math.abs(S.dif.t[1]) > c3;
      r2 += S.lev.r2; dw += S.dw; at += Math.abs(S.lev.t[1]);
    }
    this.mc = { p, lev, trd, dif, rLev: rL / N, rTrd: rT / N, rDif: rD / N, r2: r2 / N, dw: dw / N, at: at / N };
  }
};
wire("ts", ts, ["t-m-trend", "t-m-rw", "t-m-wn", "t-by", "t-bx", "t-sig", "t-n"], "t");

// =====================================================================
// Panel data: first differences and fixed effects (vs repeated cross sections)
// =====================================================================
const pan = {
  seed: 31415, Z: null, mc: null, last: null,
  TM: 10, M: [0, 1, 0.5, 2, 1.5, 3, 2.5, 4, 3.5, 5],    // common ups and downs over time, shared by x and y
  P() { return { rcs: $("p-k-rcs").checked, T: num("p-T"), N: num("p-N"), b: num("p-b"), c: num("p-c"), sig: num("p-sig"), rho: num("p-rho"), yd: $("p-yd").checked }; },
  normalsFor(seed, N) { return L.normals(seed, N * this.TM, 3); },
  data(Z, p) {
    const { N, T } = p, n = N * T, x = new Float64Array(n), y = new Float64Array(n), id = new Int32Array(n), per = new Int32Array(n);
    const s = Math.sqrt(1 - p.c * p.c), u0 = p.rho < 1 ? 1 / Math.sqrt(1 - p.rho * p.rho) : 1;
    for (let i = 0; i < N; i++) {
      let u = 0;
      for (let t = 0; t < T; t++) {
        const k = i * T + t, z = i * this.TM + t, za = p.rcs ? Z[0][z] : Z[0][i * this.TM];   // a: fixed per unit in a panel, new each time in cross sections
        u = p.rcs ? p.sig * Z[2][z] : t === 0 ? p.sig * u0 * Z[2][z] : p.rho * u + p.sig * Z[2][z];
        x[k] = 10 + 0.5 * this.M[t] + 2 * (p.c * za + s * Z[1][z]);
        y[k] = 20 + 3 * this.M[t] + p.b * x[k] + 5 * za + u;
        id[k] = p.rcs ? k + 1 : i + 1; per[k] = t;
      }
    }
    return { x, y, id, per, N, T, n, rcs: p.rcs };
  },
  // closed-form estimators via Frisch-Waugh-Lovell (fast enough for repeated samples)
  fast(d, yd) {
    const { x, y, N, T, n } = d;
    const mxT = new Float64Array(T), myT = new Float64Array(T), mxI = new Float64Array(N), myI = new Float64Array(N); let mx = 0, my = 0;
    for (let i = 0; i < N; i++) for (let t = 0; t < T; t++) { const k = i * T + t; mxT[t] += x[k] / N; myT[t] += y[k] / N; mxI[i] += x[k] / T; myI[i] += y[k] / T; mx += x[k] / n; my += y[k] / n; }
    const slope = (gx, gy, df) => {
      let sxy = 0, sxx = 0; for (let k = 0; k < gx.length; k++) { sxy += gx[k] * gy[k]; sxx += gx[k] * gx[k]; }
      const b = sxy / sxx; let ssr = 0; for (let k = 0; k < gx.length; k++) { const r = gy[k] - b * gx[k]; ssr += r * r; }
      return { b, se: Math.sqrt(ssr / df / sxx), df, gx, gy };
    };
    const px = new Float64Array(n), py = new Float64Array(n);
    for (let i = 0; i < N; i++) for (let t = 0; t < T; t++) { const k = i * T + t; px[k] = x[k] - (yd ? mxT[t] : mx); py[k] = y[k] - (yd ? myT[t] : my); }
    const pool = slope(px, py, n - (yd ? T : 1) - 1);
    if (d.rcs) return { pool };
    const fx = new Float64Array(n), fy = new Float64Array(n);
    for (let i = 0; i < N; i++) for (let t = 0; t < T; t++) { const k = i * T + t; fx[k] = x[k] - mxI[i] - (yd ? mxT[t] - mx : 0); fy[k] = y[k] - myI[i] - (yd ? myT[t] - my : 0); }
    const fe = slope(fx, fy, n - N - (yd ? T - 1 : 0) - 1);
    const m = N * (T - 1), dx = new Float64Array(m), dy = new Float64Array(m), mdx = new Float64Array(T), mdy = new Float64Array(T); let adx = 0, ady = 0;
    for (let i = 0; i < N; i++) for (let t = 1; t < T; t++) { const j = i * (T - 1) + t - 1, k = i * T + t; dx[j] = x[k] - x[k - 1]; dy[j] = y[k] - y[k - 1]; mdx[t] += dx[j] / N; mdy[t] += dy[j] / N; adx += dx[j] / m; ady += dy[j] / m; }
    for (let i = 0; i < N; i++) for (let t = 1; t < T; t++) { const j = i * (T - 1) + t - 1; dx[j] -= yd ? mdx[t] : adx; dy[j] -= yd ? mdy[t] : ady; }
    const fd = slope(dx, dy, m - (yd ? T - 1 : 1) - 1);
    return { pool, fe, fd, withinShare: fx.reduce((s, v) => s + v * v, 0) / px.reduce((s, v) => s + v * v, 0) };
  },
  // the regressions as Stata runs them, for the table and the Stata panel
  full(d, p) {
    const { x, y, N, T, n, per } = d, yd = p.yd;
    const dums = yd ? Array.from({ length: T - 1 }, (_, s) => Float64Array.from(per, t => t === s + 1 ? 1 : 0)) : [];
    const pool = L.ols([x, ...dums], y);
    if (p.rcs) return { pool };
    const m = N * (T - 1), dx = new Float64Array(m), dy = new Float64Array(m), dper = new Int32Array(m);
    for (let i = 0; i < N; i++) for (let t = 1; t < T; t++) { const j = i * (T - 1) + t - 1, k = i * T + t; dx[j] = x[k] - x[k - 1]; dy[j] = y[k] - y[k - 1]; dper[j] = t; }
    const fdd = yd ? Array.from({ length: Math.max(0, T - 2) }, (_, s) => Float64Array.from(dper, t => t === s + 2 ? 1 : 0)) : [];
    const fd = L.ols([dx, ...fdd], dy);
    // within transformation with the grand mean added back, then a degrees-of-freedom correction: what xtreg, fe does
    const mxI = new Float64Array(N), myI = new Float64Array(N);
    for (let k = 0; k < n; k++) { mxI[Math.floor(k / T)] += x[k] / T; myI[Math.floor(k / T)] += y[k] / T; }
    const mx = L.mean(x), my = L.mean(y);
    const xt = Float64Array.from(x, (v, k) => v - mxI[Math.floor(k / T)] + mx), yt = Float64Array.from(y, (v, k) => v - myI[Math.floor(k / T)] + my);
    const W = L.ols([xt, ...dums], yt), dfFE = n - N - (W.k - 1), sc = Math.sqrt(W.df / dfFE);
    const se = W.se.map(v => v * sc), tt = W.b.map((v, j) => v / se[j]);
    const fe = { ...W, se, t: tt, p: tt.map(v => L.pT(v, dfFE)), df: dfFE, rmse: W.rmse * sc };
    // the rest of the xtreg header: unit effects, between and overall R², F tests
    const bs = W.b.slice(2), xb = Float64Array.from(x, (v, k) => W.b[1] * v + (per[k] > 0 && yd ? bs[per[k] - 1] : 0));
    const ui = Array.from(mxI, (v, i) => myI[i] - W.b[1] * v - (yd ? bs.reduce((s, w) => s + w, 0) / T : 0) - W.b[0]);
    const uk = Float64Array.from(x, (_, k) => ui[Math.floor(k / T)]);
    const su = L.sd(uk), sE = fe.rmse, kx = W.k - 1;
    const Fw = ((W.sst - W.ssr) / kx) / (W.ssr / dfFE), Fu = ((pool.ssr - W.ssr) / (N - 1)) / (W.ssr / dfFE);
    fe.xt = { su, sE, rho: su * su / (su * su + sE * sE), r2w: W.r2, r2b: L.corr(myI, Array.from(mxI, v => W.b[1] * v)) ** 2, r2o: L.corr(y, xb) ** 2,
              cu: L.corr(uk, xb), Fw, pFw: L.pF(Fw, kx, dfFE), kx, Fu, pFu: L.pF(Fu, N - 1, dfFE) };
    return { pool, fd, fe };
  },
  coefLine(nm, b, se, t, pv, df) {
    const tc = L.tcrit(df, 0.05), P = L.pad, g = L.g9;
    return `${P(nm.slice(0, 12), 12)} | ${P(g(b), 10)} ${P(g(se), 10)} ${P(t.toFixed(2), 8)} ${P(pv.toFixed(3), 7)}    ${P(g(b - tc * se), 9)}   ${P(g(b + tc * se), 9)}`;
  },
  addHeads(txt, heads) {                            // Stata-style group labels for factor variables and operators
    const lines = txt.split("\n");
    for (const [row, lab, blank] of heads) {
      const i = lines.findIndex(l => l.startsWith(L.pad(row.slice(0, 12), 12) + " |"));
      if (i >= 0) lines.splice(i, 0, ...(blank ? [" ".repeat(13) + "|"] : []), ...(lab ? [L.pad(lab, 12) + " |"] : []));
    }
    return lines.join("\n");
  },
  xtOut(F, d, p) {
    const W = F.fe, X = W.xt, P = L.pad, row = (l, r) => l.padEnd(48) + r, O = [];
    O.push(row("Fixed-effects (within) regression", `Number of obs     = ${P(d.n, 10)}`));
    O.push(row("Group variable: id", `Number of groups  = ${P(d.N, 10)}`), "");
    O.push(row("R-squared:", "Obs per group:"));
    O.push(row(`     Within  = ${X.r2w.toFixed(4)}`, `${" ".repeat(14)}min = ${P(d.T, 10)}`));
    O.push(row(`     Between = ${X.r2b.toFixed(4)}`, `${" ".repeat(14)}avg = ${P(d.T.toFixed(1), 10)}`));
    O.push(row(`     Overall = ${X.r2o.toFixed(4)}`, `${" ".repeat(14)}max = ${P(d.T, 10)}`), "");
    O.push(row("", `F(${X.kx}, ${W.df})`.padEnd(18) + `= ${P(X.Fw.toFixed(2), 10)}`));
    O.push(row(`corr(u_i, Xb) = ${X.cu.toFixed(4)}`, "Prob > F".padEnd(18) + `= ${P(X.pFw.toFixed(4), 10)}`), "", "-".repeat(78));
    O.push(`${P("y", 12)} | Coefficient  Std. err.      t    P>|t|     [95% conf. interval]`, "-------------+" + "-".repeat(64));
    O.push(this.coefLine("x", W.b[1], W.se[1], W.t[1], W.p[1], W.df));
    if (p.yd) { O.push(" ".repeat(13) + "|", P("year", 12) + " |"); for (let s = 2; s < W.k; s++) O.push(this.coefLine(`${s} `, W.b[s], W.se[s], W.t[s], W.p[s], W.df)); O.push(" ".repeat(13) + "|"); }
    O.push(this.coefLine("_cons", W.b[0], W.se[0], W.t[0], W.p[0], W.df), "-------------+" + "-".repeat(64));
    O.push(`${P("sigma_u", 12)} | ${P(L.g9(X.su), 10)}`, `${P("sigma_e", 12)} | ${P(L.g9(X.sE), 10)}`, `${P("rho", 12)} | ${P(L.g9(X.rho), 10)}   (fraction of variance due to u_i)`, "-".repeat(78));
    O.push(`F test that all u_i=0: F(${d.N - 1}, ${W.df}) = ${X.Fu.toFixed(2)}`.padEnd(62) + `Prob > F = ${X.pFu.toFixed(4)}`);
    return O.join("\n");
  },
  render() {
    const p = this.P(), Z = this.Z || (this.Z = this.normalsFor(this.seed, 500));
    $("p-bo").textContent = f(p.b, 1); $("p-co").textContent = f(p.c, 2); $("p-sigo").textContent = f(p.sig, 1); $("p-rhoo").textContent = f(p.rho, 1);
    $("p-dgp").innerHTML = `True model: y<sub>it</sub> = 20 <b>${sgn(p.b)}</b>·x<sub>it</sub> + δ<sub>t</sub> + a<sub>i</sub> + u<sub>it</sub> &nbsp;·&nbsp; a<sub>i</sub> ~ N(0, 5²), corr(x, a) = <b>${f(p.c, 2)}</b> &nbsp;·&nbsp; x and y share common shifts over time (δ<sub>t</sub>) &nbsp;·&nbsp; ${p.rcs ? "<b>repeated cross sections</b>: a new set of units every period" : `<b>panel</b>: the same units every period, u persistence ρ = <b>${f(p.rho, 1)}</b>`} &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b> &nbsp;·&nbsp; N = <b>${p.N}</b> per period, T = <b>${p.T}</b>, n = <b>${p.N * p.T}</b>`;
    const d = this.data(Z, p), Fs = this.fast(d, p.yd), F = this.full(d, p);
    this.last = { p, d, Fs, F };
    const na = { R: null, names: ["x"], note: "not possible" };
    const mods = [{ title: "Pooled OLS", cls: "c-short", R: F.pool, names: ["x"], r2: f(F.pool.r2, 4), rem: "no" },
      p.rcs ? { ...na, title: "First differences" } : { title: "First differences", cls: "", R: F.fd, names: ["x"], consKey: "c_fd", r2: f(F.fd.r2, 4), rem: "yes, by differencing" },
      p.rcs ? { ...na, title: "Fixed effects", cls: "c-long" } : { title: "Fixed effects (within)", cls: "c-long", R: F.fe, names: ["x"], consKey: "c_fe", r2: f(F.fe.r2, 4) + " (within)", rem: "yes, by demeaning" }];
    $("p-tab").className = "tight";
    $("p-tab").innerHTML = L.regTable(mods, [["x", "x (Δx for FD)"], ["_cons", "constant: intercept"],
      ["c_fd", p.yd ? "constant: shift in y, period 1 → 2" : "constant: average shift in y per period"], ["c_fe", "constant: average unit intercept"]],
      [["R²", m => m.r2], ["Observations", m => m.R.n], ["Residual df", m => m.R.df], ["Year dummies", () => p.yd ? `yes (${p.T - 1})` : "no"], ["Removes a<sub>i</sub>?", m => m.rem]]);
    const bias = F.pool.b[1] - p.b, pred = 2.5 * p.c;
    let c = `<b>Pooled OLS</b>: β̂ = <span class="s">${f(F.pool.b[1], 4)}</span> vs true β = ${f(p.b, 2)} → off by <span class="s">${f(bias, 3)}</span><br>
      expected bias = Cov(x, a) / Var(x) = (2 × 5 × ${f(p.c, 2)}) / 2² = <span class="m">2.5 × corr(x, a) =</span> ${f(pred, 3)}${p.yd ? "" : " <span class=\"m\">(approximately, without year dummies)</span>"}<br>`;
    if (p.rcs) {
      c += `<br><b>First differences and fixed effects</b>: <span class="r">not possible</span>. Every one of the ${p.N * p.T} observations is a different unit, so there is no earlier value of the same unit to subtract and no unit average to remove.<br>
        <span class="m">More periods give more observations: se(β̂) = ${f(F.pool.se[1], 4)} with n = ${p.N * p.T}. The bias (expected ${f(pred, 3)}) does not shrink as n grows.</span>`;
    } else {
      const same = p.T === 2 && p.yd;
      c += `<br><b>What survives the transformations</b><br>
        share of the variation in x that is within units: ${pct(Fs.withinShare)} <span class="m">(the rest is between-unit variation, which FE and FD discard)</span><br>
        <b>First differences</b>: β̂ = <span class="l">${f(F.fd.b[1], 4)}</span>, se = ${f(F.fd.se[1], 4)}, ${F.fd.n} observations <span class="m">(each unit loses its first period)</span><br>
        <b>Fixed effects</b>: β̂ = <span class="l">${f(F.fe.b[1], 4)}</span>, se = ${f(F.fe.se[1], 4)}, df = ${F.fe.df} = ${p.N * p.T} − ${p.N} unit means − ${F.fe.k - 1} regressors<br>
        ${same ? `<span class="l">T = 2 with a period dummy: FD and FE are identical, coefficient and standard error.</span>` : `<span class="m">FD and FE differ by ${f(F.fd.b[1] - F.fe.b[1], 4)}: both are unbiased here, but they weight the data differently.</span>`}<br><br>
        <b>How big are the unit effects?</b> σ̂<sub>u</sub> = ${f(F.fe.xt.su, 3)} (true SD of a: 5) &nbsp;·&nbsp; σ̂<sub>e</sub> = ${f(F.fe.xt.sE, 3)} &nbsp;·&nbsp; ρ = ${f(F.fe.xt.rho, 3)} of the error variance is the unit effect<br>
        F test that all a<sub>i</sub> = 0: F(${p.N - 1}, ${F.fe.df}) = ${f(F.fe.xt.Fu, 2)}, p = ${fp(F.fe.xt.pFu)} ${verdict(F.fe.xt.pFu < 0.05)}`;
    }
    $("p-calc").innerHTML = c;
    // Stata
    const yr = p.yd ? " i.year" : "", ynames = p.yd ? Array.from({ length: p.T - 1 }, (_, s) => `${s + 2} `) : [];
    const poolTxt = this.addHeads(L.stataOut(F.pool, "y", ["x", ...ynames]), p.yd ? [["2 ", "year", true], ["_cons", null, true]] : []);
    if (p.rcs) {
      $("p-stata").textContent = [`. regress y x${yr}                // pooled OLS on the repeated cross sections`, "", poolTxt, "",
        ". * every id appears in exactly one year:", ". xtset id year", ". regress D.y D.x                 // error: no observations, D.y is missing for every id"].join("\n");
    } else {
      const fdn = p.yd ? Array.from({ length: p.T - 2 }, (_, s) => `${s + 3} `) : [];
      const fdTxt = this.addHeads(L.stataOut(F.fd, "D.y", ["D1.", ...fdn]), [["D1.", "x", false], ...(p.yd && p.T > 2 ? [["3 ", "year", true], ["_cons", null, true]] : [])]);
      $("p-stata").textContent = [". xtset id year", "", `. regress y x${yr}                // pooled OLS`, "", poolTxt, "",
        `. regress D.y D.x${yr}            // first differences`, "", fdTxt, "",
        `. xtreg y x${yr}, fe              // fixed effects (within)`, "", this.xtOut(F, d, p), "",
        `. regress y x${yr} i.id           // dummy for every unit (LSDV): coefficient on x = ${f(F.fe.b[1], 4)}, se = ${f(F.fe.se[1], 4)}`,
        `. xtreg y x${yr}, fe vce(cluster id)   // standard errors robust to serial correlation within id`].join("\n");
    }
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("p-cvLev"))) return;
    const { p, d, Fs, F } = this.last, cs = css("--short"), cl = css("--long");
    const xr = L.range([d.x], 0.04), yr = L.range([d.y], 0.06), mx = L.mean(d.x), my = L.mean(d.y);
    let P = L.chart($("p-cvLev"), xr, yr, { xlab: "x", ylab: "y" });
    const al = d.n > 1500 ? 0.18 : d.n > 400 ? 0.3 : 0.45;
    if (p.rcs) {
      L.dots(P, d.x, d.y, k => L.mix(css("--seq-lo"), css("--seq-hi"), d.T > 1 ? d.per[k] / (d.T - 1) : 0), { alpha: Math.min(0.8, al + 0.3) });
      $("p-leg1").innerHTML = `<span><i class="blk" style="background:var(--seq-lo)"></i>first period</span><span><i class="blk" style="background:var(--seq-hi)"></i>last period</span><span><i class="sw" style="background:var(--short)"></i>pooled OLS</span><span><i class="sw" style="background:var(--ink)"></i>true slope β</span>`;
      $("p-note1").textContent = "Every point is a different unit. Units with a high a sit high and, when corr(x, a) > 0, to the right, which tilts the pooled line. With one observation per unit there is no way to separate a from x.";
    } else {
      L.dots(P, d.x, d.y, css("--dot"), { alpha: al });
      const H = Math.min(6, d.N), b = F.fe.b[1];
      for (let i = 0; i < H; i++) {
        const xs = d.x.slice(i * d.T, (i + 1) * d.T), ys = d.y.slice(i * d.T, (i + 1) * d.T), xi = L.mean(xs), yi = L.mean(ys), lo = Math.min(...xs) - 0.4, hi = Math.max(...xs) + 0.4;
        L.line(P, [lo, hi], [yi + b * (lo - xi), yi + b * (hi - xi)], cl, { width: 2.2 });
        L.dots(P, xs, ys, cl, { alpha: 0.95, r: 3.6 });
      }
      $("p-leg1").innerHTML = `<span><i class="blk" style="background:var(--long)"></i>${Math.min(6, d.N)} units, followed over time, with the FE slope</span><span><i class="sw" style="background:var(--short)"></i>pooled OLS</span><span><i class="sw" style="background:var(--ink)"></i>true slope β</span>`;
      $("p-note1").textContent = "Each highlighted unit sits at its own height (its a), and within a unit y rises with x at roughly the true slope. Pooled OLS compares across units, so it also picks up the link between a and x.";
    }
    L.curve(P, v => my + F.pool.b[1] * (v - mx), cs, { width: 2.5, N: 2 });
    L.curve(P, v => my + p.b * (v - mx), css("--ink"), { width: 1.5, dash: [6, 4], N: 2 });
    if (p.rcs) {
      L.message($("p-cvFE"), "Not possible with repeated cross sections: each unit is observed once, so its own average is just that one observation and demeaning leaves nothing.");
      L.message($("p-cvFD"), "Not possible with repeated cross sections: there is no earlier observation of the same unit to subtract.");
    } else {
      for (const [cv, E, col, lab] of [[$("p-cvFE"), Fs.fe, cl, p.yd ? "x − x̄ᵢ (also net of year means)" : "x − x̄ᵢ"], [$("p-cvFD"), Fs.fd, css("--ink"), p.yd ? "Δx (net of year means)" : "Δx (net of its mean)"]]) {
        const Q = L.chart(cv, L.range([E.gx], 0.05), L.range([E.gy], 0.06), { xlab: lab, ylab: cv.id === "p-cvFE" ? "y − ȳᵢ" : "Δy", zeroY: true });
        L.dots(Q, E.gx, E.gy, css("--dot"), { alpha: al });
        L.curve(Q, v => E.b * v, col, { width: 2.5, N: 2 });
      }
    }
    // repeated samples
    const cv = $("p-cvMC");
    if (!this.mc) { L.message(cv, "Press “Run 300 samples” to see the sampling distributions of the three estimators around the true β."); $("p-mcstats").innerHTML = ""; return; }
    const mc = this.mc, sets = [mc.pool, ...(mc.rcs ? [] : [mc.fe, mc.fd])], all = sets.flat();
    const xr2 = L.range([all], 0.05, [mc.p.b - 1e-9, mc.p.b + 1e-9]), bins = 40, bw = (xr2[1] - xr2[0]) / bins, R = mc.pool.length;
    const peak = Math.max(...sets.map(v => L.histMax(v, xr2[0], xr2[1], bins))) / (R * bw);
    P = L.chart(cv, xr2, [0, peak * 1.12], { xlab: "estimate of β", ylab: "density" });
    L.hist(P, mc.pool, bins, cs, { scale: 1 / (R * bw), alpha: 0.45 });
    if (!mc.rcs) {
      L.hist(P, mc.fe, bins, cl, { scale: 1 / (R * bw), alpha: 0.45 });
      const c = new Array(bins).fill(0); for (const v of mc.fd) { const i = Math.floor((v - xr2[0]) / bw); if (i >= 0 && i < bins) c[i]++; }
      const xs = [], ys = []; c.forEach((k, i) => { xs.push(xr2[0] + i * bw, xr2[0] + (i + 1) * bw); ys.push(k / (R * bw), k / (R * bw)); });
      L.line(P, xs, ys, css("--ink"), { width: 2 });
    }
    L.vline(P, mc.p.b, css("--reject"), { width: 2, label: "true β = " + f(mc.p.b, 2) });
    const s3 = (lab, v, cov) => stat(lab, `mean ${f(L.mean(v), 3)} · SD ${f(L.sd(v), 4)} · coverage ${pct(cov)}`);
    $("p-mcstats").innerHTML = s3("pooled OLS", mc.pool, mc.cPool) + (mc.rcs ? stat("first differences, fixed effects", "not possible: no unit is observed twice") : s3("first differences", mc.fd, mc.cFd) + s3("fixed effects", mc.fe, mc.cFe));
  },
  runMC() {
    const p = this.P(), R = 300, pool = [], fe = [], fd = []; let cP = 0, cE = 0, cD = 0;
    this.runs = (this.runs || 0) + 1;
    const ok = (e) => Math.abs(e.b - p.b) <= L.tcrit(e.df, 0.05) * e.se;
    for (let r = 0; r < R; r++) {
      const d = this.data(this.normalsFor(this.seed + 7000 + 1000 * this.runs + r, p.N), p), E = this.fast(d, p.yd);
      pool.push(E.pool.b); cP += ok(E.pool);
      if (!p.rcs) { fe.push(E.fe.b); fd.push(E.fd.b); cE += ok(E.fe); cD += ok(E.fd); }
    }
    this.mc = { p, rcs: p.rcs, pool, fe, fd, cPool: cP / R, cFe: cE / R, cFd: cD / R };
  }
};
wire("pan", pan, ["p-k-panel", "p-k-rcs", "p-T", "p-N", "p-b", "p-c", "p-sig", "p-rho", "p-yd"], "p");

// =====================================================================
// Least squares & R²
// =====================================================================
const ls = {
  seed: 1601, Z: null, last: null,
  P() { return { b1: num("s-b1"), sig: num("s-sig"), n: num("s-n"), ys: num("s-ys"), yh: num("s-yh"), show: $("s-show").checked }; },
  render() {
    const p = this.P(), Z = getZ(this, 2), n = p.n;
    $("s-b1o").textContent = f(p.b1, 1); $("s-sigo").textContent = f(p.sig, 1); $("s-yso").textContent = f(p.ys, 2);
    const x = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) { x[i] = 10 + 2 * Z[0][i]; y[i] = 100 + p.b1 * x[i] + p.sig * Z[1][i]; }
    const xb = L.mean(x), yb = L.mean(y);
    let Sxy = 0, Sxx = 0, Syy = 0; for (let i = 0; i < n; i++) { Sxy += (x[i] - xb) * (y[i] - yb); Sxx += (x[i] - xb) ** 2; Syy += (y[i] - yb) ** 2; }
    const R = Syy > 1e-12 ? L.ols([x], y) : null;
    const b1 = Sxy / Sxx, b0 = yb - b1 * xb;
    const ssrAt = b => Syy - 2 * b * Sxy + b * b * Sxx;          // SSR of the line through the means with slope b
    const mine = ssrAt(p.ys) + n * p.yh * p.yh;
    const ssr = ssrAt(b1), sse = Syy - ssr, r = Syy > 1e-12 ? Sxy / Math.sqrt(Sxx * Syy) : NaN;
    $("s-yho").textContent = `${f(yb + p.yh, 2)} (d = ${f(p.yh, 2)})`;
    $("s-dgp").innerHTML = `True model: y = 100 <b>${sgn(p.b1)}</b>·x + u &nbsp;·&nbsp; x ~ N(10, 2²) &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b> &nbsp;·&nbsp; n = <b>${n}</b> &nbsp;·&nbsp; your line: ŷ = ${f(yb + p.yh - p.ys * xb, 2)} ${sgn(p.ys, 2)}·x`;
    this.last = { p, x, y, xb, yb, b0, b1, Sxx, Sxy, Syy, ssr, sse, mine, r, ssrAt, R };
    // bars: SST, SSE + SSR, yours
    const mx = Math.max(Syy, mine) || 1, w = v => (100 * v / mx).toFixed(2) + "%";
    $("s-bars").innerHTML =
      `<div class="bar"><span>SST = Σ(yᵢ − ȳ)²</span><span class="track"><span class="fill" style="width:${w(Syy)};background:var(--muted)"></span></span><span class="num">${f(Syy, 0)}</span></div>
       <div class="bar"><span>SSE = Σ(ŷᵢ − ȳ)² (explained)</span><span class="track"><span class="fill" style="width:${w(sse)};background:var(--long)"></span></span><span class="num">${f(sse, 0)}</span></div>
       <div class="bar"><span>SSR = Σûᵢ² (OLS residuals)</span><span class="track"><span class="fill" style="width:${w(ssr)};background:var(--long);opacity:.45"></span></span><span class="num">${f(ssr, 0)}</span></div>
       <div class="bar"><span>Your line: SSR</span><span class="track"><span class="fill" style="width:${w(mine)};background:var(--short)"></span></span><span class="num">${f(mine, 0)}</span></div>`;
    const sx = Math.sqrt(Sxx / (n - 1)), sy = Math.sqrt(Syy / (n - 1)), cov = Sxy / (n - 1), ar = Math.abs(r);
    const strength = !isFinite(r) ? "" : ar === 0 ? "none" : ar <= 0.3 ? "weak" : ar <= 0.7 ? "moderate" : "strong";
    const sumRes = R ? R.res.reduce((a, v) => a + v, 0) : 0;
    $("s-calc").innerHTML = `<b>Least squares formulas</b><br>
      β̂₁ = Σ(xᵢ − x̄)(yᵢ − ȳ) / Σ(xᵢ − x̄)² = ${f(Sxy, 2)} / ${f(Sxx, 2)} = <span class="l">${f(b1, 4)}</span><br>
      β̂₀ = ȳ − β̂₁·x̄ = ${f(yb, 3)} − ${f(b1, 4)} × ${f(xb, 3)} = <span class="l">${f(b0, 3)}</span><br>
      Σûᵢ = ${f(Math.abs(sumRes) < 1e-8 ? 0 : sumRes, 6)} <span class="m">(OLS residuals always sum to zero)</span><br><br>
      <b>Goodness of fit</b><br>
      SST = SSE + SSR: ${f(Syy, 1)} = ${f(sse, 1)} + ${f(ssr, 1)}<br>
      r² = SSE / SST = ${f(sse, 1)} / ${f(Syy, 1)} = <span class="l">${f(sse / Syy, 4)}</span> <span class="m">→ x explains ${f(100 * sse / Syy, 1)}% of the variability of y</span><br>
      Cov(x, y) = ${f(cov, 3)} &nbsp;·&nbsp; r = Cov / (sₓ·s_y) = ${f(cov, 3)} / (${f(sx, 3)} × ${f(sy, 3)}) = <span class="l">${f(r, 4)}</span> <span class="m">(${strength})</span><br>
      r² = (${f(r, 4)})² = ${f(r * r, 4)} &nbsp;·&nbsp; r = β̂₁·sₓ/s_y = ${f(b1 * sx / sy, 4)}<br><br>
      <b>Your line</b>: SSR = ${f(mine, 1)} = ${f(ssrAt(p.ys), 1)} (slope) + ${n}·${f(p.yh, 2)}² (height) &nbsp;·&nbsp; ${mine <= ssr + 1e-6 ? `<span class="l">matches OLS</span>` : `<span class="s">${f(100 * (mine / ssr - 1), 1)}% worse than OLS</span>`}`;
    $("s-stata").textContent = R ? [". regress y x", "", L.stataOut(R, "y", ["x"]), "",
      ". predict yhat, xb               // fitted values ŷ",
      ". gen residuals = y - yhat       // residuals û",
      `. summarize residuals            // mean is 0: the residuals sum to zero`,
      `. correlate y x                  // r = ${f(r, 4)}, and r² = ${f(r * r, 4)} = R² above`].join("\n")
      : "σ = 0 and β₁ = 0: y is constant, there is nothing to explain.";
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("s-cvFit"))) return;
    const { p, x, y, xb, yb, b0, b1, ssr, mine, ssrAt } = this.last;
    const yl = v => yb + p.yh + p.ys * (v - xb);
    const P = L.chart($("s-cvFit"), L.range([x], 0.06), L.range([y], 0.12, [yl(Math.min(...x)), yl(Math.max(...x))]), { xlab: "x", ylab: "y" });
    L.clip(P, ctx => {
      ctx.strokeStyle = L.alpha(css("--short"), 0.55); ctx.lineWidth = 2;
      for (let i = 0; i < x.length && x.length <= 120; i++) { ctx.beginPath(); ctx.moveTo(P.X(x[i]), P.Y(y[i])); ctx.lineTo(P.X(x[i]), P.Y(yl(x[i]))); ctx.stroke(); }
    });
    L.dots(P, x, y, css("--dot"), { alpha: 0.85 });
    if (p.show) L.curve(P, v => b0 + b1 * v, css("--long"), { N: 2, width: 2.5 });
    L.curve(P, yl, css("--short"), { N: 2, width: 2.5 });
    P.ctx.fillStyle = css("--ink"); P.ctx.beginPath(); P.ctx.arc(P.X(xb), P.Y(yb), 5, 0, 7); P.ctx.fill();
    L.label(P, "(x̄, ȳ)", P.X(xb), P.Y(yb) + 6, css("--ink"));
    // SSR curve
    const lo = Math.min(p.ys, b1) - 3, hi = Math.max(p.ys, b1) + 3;
    const Q = L.chart($("s-cvSSR"), [lo, hi], [0, Math.max(ssrAt(lo), ssrAt(hi), mine) * 1.05], { xlab: "slope", ylab: "SSR" });
    L.curve(Q, ssrAt, css("--long"));
    L.vline(Q, b1, css("--long"), { width: 1.2, dash: [3, 3], label: "OLS β̂₁ = " + f(b1, 3), row: 1 });
    const c = Q.ctx; c.fillStyle = css("--long"); c.beginPath(); c.arc(Q.X(b1), Q.Y(ssr), 5, 0, 7); c.fill();
    c.strokeStyle = css("--short"); c.setLineDash([3, 3]); c.lineWidth = 1.5; c.beginPath(); c.moveTo(Q.X(p.ys), Q.Y(ssrAt(p.ys))); c.lineTo(Q.X(p.ys), Q.Y(mine)); c.stroke(); c.setLineDash([]);
    c.fillStyle = css("--short"); c.beginPath(); c.arc(Q.X(p.ys), Q.Y(mine), 6, 0, 7); c.fill();
    L.label(Q, "your SSR", Q.X(p.ys), Q.Y(mine) - 18, css("--short"));
  }
};
wire("ls", ls, ["s-b1", "s-sig", "s-n", "s-ys", "s-yh", "s-show"], "s");
$("s-snap") && $("s-snap").addEventListener("click", () => { const l = ls.last; if (!l) return; $("s-ys").value = l.b1; $("s-yh").value = 0; $("s-show").checked = true; ls.render(); });

// =====================================================================
// Logarithms
// =====================================================================
const FORMS = {
  ll: { name: "level-level", eq: b => `y = 20 ${sgn(b, 2)}·x + u`, rng: [-1, 3, 0.05, 1.5], sd: 3, logy: false, logx: false, b0: 20 },
  gl: { name: "log-level", eq: b => `ln y = 2 ${sgn(b, 3)}·x + u`, rng: [-0.1, 0.1, 0.005, 0.05], sd: 0.15, logy: true, logx: false, b0: 2 },
  lg: { name: "level-log", eq: b => `y = 20 ${sgn(b, 2)}·ln x + u`, rng: [-10, 20, 0.5, 10], sd: 3, logy: false, logx: true, b0: 20 },
  gg: { name: "log-log", eq: b => `ln y = 1 ${sgn(b, 2)}·ln x + u`, rng: [-1, 2, 0.05, 0.2], sd: 0.15, logy: true, logx: true, b0: 1 }
};
const logs = {
  seed: 2718, Z: null, last: null, form: "gg",
  P() { return { form: $("g-form").value, fit: $("g-fit").value, b1: num("g-b1"), k: num("g-noise"), n: num("g-n") }; },
  render() {
    let p = this.P();
    if (p.form !== this.form) {        // new true form: reset the slider to that form's scale
      const [a, b, st, v] = FORMS[p.form].rng, s = $("g-b1"); s.min = a; s.max = b; s.step = st; s.value = v; this.form = p.form; p = this.P();
    }
    const F = FORMS[p.form], Z = getZ(this, 2), n = p.n, sd = F.sd * p.k;
    const dec = F.rng[2] < 0.01 ? 3 : 2;
    $("g-b1o").textContent = f(p.b1, dec); $("g-noiseo").textContent = "σ = " + f(sd, 3);
    $("g-dgp").innerHTML = `True model (${F.name}): <b>${F.eq(p.b1)}</b> &nbsp;·&nbsp; x = 10·e^(0.5z), so x is positive and right-skewed &nbsp;·&nbsp; σ = <b>${f(sd, 3)}</b> &nbsp;·&nbsp; n = <b>${n}</b>`;
    const x = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      x[i] = 10 * Math.exp(0.5 * Z[0][i]);
      const rhs = F.b0 + p.b1 * (F.logx ? Math.log(x[i]) : x[i]) + sd * Z[1][i];
      y[i] = F.logy ? Math.exp(rhs) : rhs;
    }
    const pos = y.every(v => v > 0), lx = x.map(Math.log), ly = pos ? y.map(Math.log) : null;
    const fits = {};
    for (const k of ["ll", "gl", "lg", "gg"]) {
      const G = FORMS[k]; if (G.logy && !pos) { fits[k] = null; continue; }
      fits[k] = L.ols([G.logx ? lx : x], G.logy ? ly : y);
    }
    const trueMean = v => { const rhs = F.b0 + p.b1 * (F.logx ? Math.log(v) : v); return F.logy ? Math.exp(rhs + sd * sd / 2) : rhs; };
    this.last = { p, F, x, y, lx, ly, fits, pos, trueMean };
    this.compare(p, y, fits, pos);
    { const G = FORMS[p.fit], R = fits[p.fit], yv = G.logy ? "lny" : "y", xv = G.logx ? "lnx" : "x";
      $("g-stata").textContent = R ? [...(G.logy ? [". gen lny = ln(y)"] : []), ...(G.logx ? [". gen lnx = ln(x)"] : []), `. regress ${yv} ${xv}               // ${G.name}`, "",
        L.stataOut(R, yv, [xv]), "", "// For levels R² and adjustment factors, see the commands under “Comparing fit across y and ln y”."].join("\n")
        : "// Some y ≤ 0: ln(y) is missing for those observations."; }
    // table
    const models = ["ll", "gl", "lg", "gg"].map(k => ({ title: FORMS[k].name, cls: k === p.fit ? "c-long" : "", R: fits[k], names: ["x"], note: "needs y > 0", dec: 4 }));
    $("g-tab").innerHTML = L.regTable(models, [["x", "β̂₁ (on x or ln x)"], ["_cons", "constant"]], [
      ["dependent variable", m => FORMS[["ll", "gl", "lg", "gg"][models.indexOf(m)]].logy ? "ln y" : "y"],
      ["R²", m => f(m.R.r2, 4)], ["Root MSE", m => f(m.R.rmse, 4)]]);
    // interpretation
    const R = fits[p.fit], G = FORMS[p.fit];
    if (!R) { $("g-interp").innerHTML = `<span class="r">Some y values are ≤ 0, so ln y does not exist. Lower the noise or pick a level-y model.</span>`; this.draw(); return; }
    const b = R.b[1], xm = L.mean(x);
    const yhat = v => { const rhs = R.b[0] + b * (G.logx ? Math.log(v) : v); return G.logy ? Math.exp(rhs + R.rmse ** 2 / 2) : rhs; };
    // effect of x at x̄ implied by a model of form k with slope s and mean function mu
    const effects = (k, s, mu) => ({ dydx: { ll: s, gl: s * mu, lg: s / xm, gg: s * mu / xm }[k], elas: { ll: s * xm / mu, gl: s * xm, lg: s / mu, gg: s }[k] });
    const sentence = (k, s, d, hat) => {
      const B = hat ? "β̂₁" : "β₁";
      return {
        ll: `x +1 unit → y changes by ${B} = <b>${f(s, d)}</b> units`,
        gl: `x +1 unit → y changes by about 100·${B} = <b>${f(100 * s, 2)}%</b>`,
        lg: `x +1% → y changes by ${B}/100 = <b>${f(s / 100, 4)}</b> units`,
        gg: `x +1% → y changes by about ${B} = <b>${f(s, 3)}%</b> (constant elasticity)`
      }[k];
    };
    const eqn = (k, b0, s, d) => `${FORMS[k].logy ? "ln y" : "y"} = ${f(b0, d)} ${sgn(s, d)}·${FORMS[k].logx ? "ln x" : "x"}`;
    const T = effects(p.form, p.b1, trueMean(xm)), E = effects(p.fit, b, yhat(xm)), same = p.fit === p.form;
    const row = (lab, a1, a2) => `<tr><td>${lab}</td><td>${a1}</td><td>${a2}</td></tr>`;
    $("g-interp").innerHTML = `<div class="tablewrap"><table class="interp"><thead><tr><th scope="col"></th><th scope="col">True model (${F.name})</th><th scope="col" class="c-long">Model you fit (${G.name})</th></tr></thead><tbody>
      ${row("equation", eqn(p.form, F.b0, p.b1, dec), eqn(p.fit, R.b[0], b, 4))}
      ${row("slope means", sentence(p.form, p.b1, dec, false), sentence(p.fit, b, 4, true))}
      ${row(`dy/dx at x̄ = ${f(xm, 1)} (effect of +1 unit of x)`, f(T.dydx, 3), f(E.dydx, 3))}
      ${row("elasticity at x̄: %Δy per 1% Δx", f(T.elas, 3), f(E.elas, 3))}
      </tbody></table></div>
      <p style="margin:8px 0 0">${same
        ? `<span class="l">You are fitting the true functional form,</span> so β̂₁ = ${f(b, 4)} estimates β₁ = ${f(p.b1, dec)} directly.`
        : `<span class="s">You are fitting a different functional form,</span> so β̂₁ is not an estimate of β₁: the two slopes are in different units. Compare the last two rows instead, which put both models on the same scale. ${Math.abs(E.dydx / T.dydx - 1) < 0.15 ? "Here the fitted model gets the effect at x̄ roughly right, but it is wrong about how the effect changes as x moves away from x̄." : `Here even the effect at x̄ is off by ${f(100 * Math.abs(E.dydx / T.dydx - 1), 0)}%.`}`}</p>`;
    $("g-levnote").textContent = G.logy ? "For log-y models the curve is exp(fitted ln y) × e^(σ̂²/2): the usual adjustment, because exp(mean of ln y) understates the mean of y." : "";
    this.draw();
  },
  compare(p, y, fits, pos) {
    const n = y.length, ybar = L.mean(y), SST = L.sst(y);
    const r2lev = yh => { let s = 0; for (let i = 0; i < n; i++) s += (y[i] - yh[i]) ** 2; return 1 - s / SST; };
    const order = ["ll", "lg", "gl", "gg"];
    const rows = order.map(k => {
      const G = FORMS[k], R = fits[k]; if (!R) return `<tr><td>${G.name}</td><td>${G.logy ? "ln y" : "y"}</td><td class="na" colspan="2">needs y &gt; 0</td></tr>`;
      const yh = G.logy ? R.fit.map(Math.exp) : R.fit, c2 = L.corr(y, yh) ** 2;
      return `<tr${k === p.fit ? ' class="hl"' : ""}><td>${G.name}</td><td>${G.logy ? "ln y" : "y"}</td><td>${f(R.r2, 4)}</td><td><b>${f(c2, 4)}</b></td></tr>`;
    });
    $("g-cmp").innerHTML = `<thead><tr><th scope="col">Model</th><th scope="col">dependent variable</th><th scope="col">R² as reported</th><th scope="col">R² in levels = corr(y, ŷ)²</th></tr></thead><tbody>${rows.join("")}</tbody>`;
    // adjustment for one log-y model: the chosen fit if it is log-y, otherwise log-log
    const k = FORMS[p.fit].logy ? p.fit : "gg", R = fits[k];
    if (!R) { this.adj = null; $("g-adj").innerHTML = `<span class="r">Some y values are ≤ 0, so ln y and the log models do not exist. Lower the noise.</span>`; $("g-bars").innerHTML = ""; return; }
    const mh = R.fit.map(Math.exp), uh = R.res;
    const aN = Math.exp(R.rmse ** 2 / 2), aS = L.mean(uh.map(Math.exp));
    let sym = 0, smm = 0; for (let i = 0; i < n; i++) { sym += y[i] * mh[i]; smm += mh[i] * mh[i]; }
    const aB = sym / smm, c2 = L.corr(y, mh) ** 2;
    const opts = [["unadjusted (× 1)", 1, "var(--short)"], ["normal: exp(σ̂²/2)", aN, "var(--long)"], ["smearing: mean exp(ûᵢ)", aS, "var(--long)"], ["best in levels: α̌", aB, "var(--long)"]];
    const res = opts.map(([lab, a, col]) => { const yh = mh.map(v => a * v); return { lab, a, col, r2: r2lev(yh), mean: L.mean(yh) }; });
    this.adj = { k, mh, aS, y };
    $("g-adj").innerHTML = `Using the <b>${FORMS[k].name}</b> model${k !== p.fit ? " (pick a log-y model under “Fit” to switch)" : ""}: m̂ᵢ = exp(ln ŷᵢ), σ̂ = ${f(R.rmse, 3)}<br>
      exp(σ̂²/2) = <span class="l">${f(aN, 4)}</span> &nbsp;·&nbsp; smearing = <span class="l">${f(aS, 4)}</span> &nbsp;·&nbsp; α̌ = Σyᵢm̂ᵢ / Σm̂ᵢ² = <span class="l">${f(aB, 4)}</span><br>
      mean of y = ${f(ybar, 2)} &nbsp;·&nbsp; mean of predictions: ${res.map(r => `${r.lab.split(":")[0]} ${f(r.mean, 2)}`).join(" · ")}<br>
      corr(y, m̂)² = <b>${f(c2, 4)}</b> for every factor &nbsp;·&nbsp; 1 − SSR/SST in levels:`;
    const pctw = v => (100 * Math.max(0, Math.min(1, v))).toFixed(1) + "%";
    $("g-bars").innerHTML = res.map(r => `<div class="bar"><span>${r.lab}</span><span class="track"><span class="fill" style="width:${pctw(r.r2)};background:${r.col}"></span><span class="mark" style="left:${pctw(c2)}"></span></span><span class="num">${r.r2 < 0 ? "&lt; 0" : f(r.r2, 4)}</span></div>`).join("");
  },
  draw() {
    if (!this.last || !visible($("g-cvLev"))) return;
    const { p, x, y, lx, ly, fits, trueMean } = this.last, G = FORMS[p.fit], R = fits[p.fit];
    if (this.adj) {
      const { mh, aS } = this.adj, adj = mh.map(v => aS * v), lim = L.range([y, mh, adj], 0.05);
      const Pp = L.chart($("g-cvPred"), lim, lim, { xlab: "predicted y", ylab: "actual y" });
      L.curve(Pp, v => v, css("--ink"), { N: 2, width: 1.5 });
      L.dots(Pp, mh, y, css("--short"), { alpha: 0.6 });
      L.dots(Pp, adj, y, css("--long"), { alpha: 0.6 });
    } else L.message($("g-cvPred"), "No log-y model available for these data.");
    let P = L.chart($("g-cvLev"), L.range([x], 0.04), L.range([y], 0.08), { xlab: "x", ylab: "y" });
    L.dots(P, x, y, css("--dot"), { alpha: 0.55 });
    L.curve(P, trueMean, css("--ink"), { dash: [6, 4], width: 1.8 });
    if (R) L.curve(P, v => { const rhs = R.b[0] + R.b[1] * (G.logx ? Math.log(Math.max(v, 1e-9)) : v); return G.logy ? Math.exp(rhs + R.rmse ** 2 / 2) : rhs; }, css("--long"));
    const tx = G.logx ? lx : x, ty = G.logy ? ly : y;
    if (!R || !ty) { L.message($("g-cvTr"), "ln y is undefined for y ≤ 0."); return; }
    P = L.chart($("g-cvTr"), L.range([tx], 0.04), L.range([ty], 0.08), { xlab: G.logx ? "ln x" : "x", ylab: G.logy ? "ln y" : "y" });
    L.dots(P, tx, ty, css("--dot"), { alpha: 0.55 });
    L.curve(P, v => R.b[0] + R.b[1] * v, css("--long"), { N: 2 });
  }
};
wire("logs", logs, ["g-form", "g-fit", "g-b1", "g-noise", "g-n"], "g");

// =====================================================================
// Sampling distribution, CIs and the t-test
// =====================================================================
const ci = {
  seed: 1402, Z: null, mc: null, last: null,
  P() { return { b1: num("c-b1"), sig: num("c-sig"), n: num("c-n"), lev: num("c-lev") }; },
  xs(n) { const Z = getZ(this, 2); return Z[0].subarray(0, n).map(z => 10 + 2 * z); },
  ys(x, p, e) { return x.map((v, i) => 100 + p.b1 * v + p.sig * e[i]); },
  render() {
    const p = this.P(), Z = getZ(this, 2), n = p.n, x = this.xs(n), y = this.ys(x, p, Z[1]);
    $("c-b1o").textContent = f(p.b1, 1); $("c-sigo").textContent = f(p.sig, 1);
    $("c-dgp").innerHTML = `True model: y = 100 <b>${sgn(p.b1)}</b>·x + u, &nbsp;u ~ N(0, σ²) &nbsp;·&nbsp; x ~ N(10, 2²) &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b> &nbsp;·&nbsp; n = <b>${n}</b>`;
    const R = L.ols([x], y), SSTx = L.sst(x), a = 1 - p.lev, tc = L.tcrit(R.df, a), lv = Math.round(100 * p.lev);
    const lo = R.b[1] - tc * R.se[1], hi = R.b[1] + tc * R.se[1], sdTrue = p.sig / Math.sqrt(SSTx);
    const others = []; for (let r = 0; r < 30; r++) { const e = L.normals(this.seed + 500 + r, n, 1)[0]; others.push(L.ols([x], this.ys(x, p, e)).b); }
    this.last = { p, x, y, R, SSTx, tc, lo, hi, sdTrue, others, lv };
    const rej = Math.abs(R.t[1]) > tc;
    $("c-calc").innerHTML = `<b>Standard error</b><br>
      σ̂ = √[SSR/(n − 2)] = √(${f(R.ssr, 1)} / ${R.df}) = ${f(R.rmse, 3)} <span class="m">(Root MSE)</span><br>
      se(β̂₁) = σ̂ / √Σ(xᵢ − x̄)² = ${f(R.rmse, 3)} / √${f(SSTx, 2)} = <span class="l">${f(R.se[1], 4)}</span> <span class="m">(true sd(β̂₁) = σ/√SSTₓ = ${f(sdTrue, 4)})</span><br><br>
      <b>${lv}% confidence interval</b><br>
      β̂₁ ± t·se(β̂₁) = ${f(R.b[1], 3)} ± ${f(tc, 3)} × ${f(R.se[1], 4)} = <span class="l">[${f(lo, 3)}, ${f(hi, 3)}]</span> <span class="m">(t with df = n − 2 = ${R.df})</span><br>
      <span class="m">${lo <= p.b1 && p.b1 <= hi ? "This interval contains the true β₁." : "This interval misses the true β₁: it happens to " + (100 - lv) + "% of intervals."}</span><br><br>
      <b>t-test of H₀: β₁ = 0</b>, α = ${f(a, 2)}<br>
      t = β̂₁ / se(β̂₁) = ${f(R.b[1], 3)} / ${f(R.se[1], 4)} = <span class="l">${f(R.t[1], 3)}</span> &nbsp;·&nbsp; critical |t| = ${f(tc, 3)} &nbsp;·&nbsp; p = ${fp(R.p[1])} &nbsp;${verdict(rej)}`;
    $("c-stata").textContent = [`. regress y x${lv === 95 ? "" : `, level(${lv})`}`, "", L.stataOut(R, "y", ["x"], p.lev), "",
      `.                                // se(β̂₁) = Root MSE / √SSTₓ = ${f(R.rmse, 4)} / √${f(SSTx, 2)} = ${f(R.se[1], 4)}`,
      `.                                // t = β̂₁ / se = ${f(R.t[1], 2)}, p = ${fp(R.p[1])}`].join("\n");
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("c-cvFit"))) return;
    const { p, x, y, R, lo, hi, sdTrue, others } = this.last;
    let P = L.chart($("c-cvFit"), L.range([x], 0.06), L.range([y], 0.12), { xlab: "x", ylab: "y" });
    for (const b of others) L.curve(P, v => b[0] + b[1] * v, L.alpha(css("--muted"), 0.45), { N: 2, width: 1 });
    L.dots(P, x, y, css("--dot"), { alpha: 0.85 });
    L.curve(P, v => 100 + p.b1 * v, css("--ink"), { N: 2, width: 1.8, dash: [6, 4] });
    L.curve(P, v => R.b[0] + R.b[1] * v, css("--long"), { N: 2 });
    // sampling distribution
    const w = 4.2 * Math.max(sdTrue, R.se[1]), xr = [Math.min(p.b1 - w, lo), Math.max(p.b1 + w, hi)];
    const pdf = v => Math.exp(-0.5 * ((v - p.b1) / sdTrue) ** 2) / (sdTrue * Math.sqrt(2 * Math.PI));
    const ymax = pdf(p.b1) * 1.25;
    P = L.chart($("c-cvDist"), xr, [0, ymax], { xlab: "β̂₁", ylab: "density" });
    if (this.mc) { const bins = 36, bw = (xr[1] - xr[0]) / bins; L.hist(P, this.mc.b, bins, css("--long"), { scale: 1 / (this.mc.b.length * bw), alpha: 0.45 }); }
    L.curve(P, pdf, css("--ink"), { width: 2 });
    L.vline(P, p.b1, css("--ink"), { width: 1.2, dash: [3, 3], label: "true β₁", row: 0 });
    const c = P.ctx, yy = P.Y(ymax * 0.06);
    c.strokeStyle = css("--short"); c.lineWidth = 5; c.lineCap = "round"; c.beginPath(); c.moveTo(P.X(lo), yy); c.lineTo(P.X(hi), yy); c.stroke(); c.lineCap = "butt";
    L.vline(P, R.b[1], css("--short"), { width: 2.5, label: "β̂₁ = " + f(R.b[1], 3), row: 1 });
    // MC stats
    if (!this.mc) { $("c-mcstats").innerHTML = `<div><span class="k">Press “Run 1,000 samples” to fill the histogram.</span></div>`; return; }
    const m = this.mc;
    $("c-mcstats").innerHTML = stat("mean β̂₁ (true " + f(m.p.b1, 1) + ")", f(L.mean(m.b), 4)) + stat("SD of β̂₁ across samples", f(L.sd(m.b), 4)) +
      stat("σ / √SSTₓ (theory)", f(m.sdTrue, 4)) + stat("average se(β̂₁)", f(L.mean(m.se), 4)) +
      stat(`${Math.round(100 * m.p.lev)}% CIs containing true β₁`, pct(m.cover)) + stat("rejected H₀: β₁ = 0", pct(m.rej) + (m.p.b1 === 0 ? " (H₀ true: ≈ α)" : " (H₀ false: power)"));
  },
  runMC() {
    const p = this.P(), n = p.n, x = this.xs(n), N = 1000, b = [], se = []; let cover = 0, rej = 0, tc = null;
    for (let r = 0; r < N; r++) {
      const R = L.ols([x], this.ys(x, p, L.normals(this.seed + 5000 + r, n, 1)[0]));
      if (tc === null) tc = L.tcrit(R.df, 1 - p.lev);
      b.push(R.b[1]); se.push(R.se[1]);
      if (Math.abs(R.b[1] - p.b1) <= tc * R.se[1]) cover++; if (Math.abs(R.t[1]) > tc) rej++;
    }
    this.mc = { p, b, se, cover: cover / N, rej: rej / N, sdTrue: p.sig / Math.sqrt(L.sst(x)) };
  }
};
wire("ci", ci, ["c-b1", "c-sig", "c-n", "c-lev"], "c");

// =====================================================================
// ANOVA, F-test and prediction
// =====================================================================
const anova = {
  seed: 1714, Z: null, last: null,
  P() { return { b1: num("a-b1"), sig: num("a-sig"), n: num("a-n"), a: num("a-a"), xs: num("a-xs") }; },
  render() {
    const p = this.P(), Z = getZ(this, 2), n = p.n;
    $("a-b1o").textContent = f(p.b1, 1); $("a-sigo").textContent = f(p.sig, 1); $("a-xso").textContent = f(p.xs, 2);
    $("a-dgp").innerHTML = `True model: y = 100 <b>${sgn(p.b1)}</b>·x + u &nbsp;·&nbsp; x ~ N(10, 2²) &nbsp;·&nbsp; σ = <b>${p.sig.toFixed(1)}</b> &nbsp;·&nbsp; n = <b>${n}</b>`;
    const x = new Float64Array(n), y = new Float64Array(n);
    for (let i = 0; i < n; i++) { x[i] = 10 + 2 * Z[0][i]; y[i] = 100 + p.b1 * x[i] + p.sig * Z[1][i]; }
    const R = L.ols([x], y), xb = L.mean(x), SSTx = L.sst(x), k = 1, df = n - 2;
    const MSE = R.sse / k, MSR = R.ssr / df, MST = R.sst / (n - 1), F = MSE / MSR, Fc = L.Fcrit(1, df, p.a), pF = L.pF(F, 1, df);
    $("a-anova").className = "anova";
    $("a-anova").innerHTML = `<thead><tr><th scope="col"></th><th scope="col">Sum of squares</th><th scope="col">df</th><th scope="col">Mean square = SS/df</th></tr></thead><tbody>
      <tr><td>Explained (Stata: Model)</td><td>SSE = ${f(R.sse, 2)}</td><td>k = ${k}</td><td>${f(MSE, 2)}</td></tr>
      <tr><td>Unexplained (Stata: Residual)</td><td>SSR = ${f(R.ssr, 2)}</td><td>n − k − 1 = ${df}</td><td>${f(MSR, 2)} <span class="se">= σ̂², so σ̂ = ${f(R.rmse, 3)}</span></td></tr>
      <tr><td>Total</td><td>SST = ${f(R.sst, 2)}</td><td>n − 1 = ${n - 1}</td><td>${f(MST, 2)} <span class="se">= variance of y</span></td></tr></tbody>`;
    $("a-fcalc").innerHTML = `F = [SSE/k] / [SSR/(n − k − 1)] = ${f(MSE, 2)} / ${f(MSR, 2)} = <span class="l">${f(F, 3)}</span><br>
      F = [r²/k] / [(1 − r²)/(n − k − 1)] = (${f(R.r2, 4)}/1) / (${f(1 - R.r2, 4)}/${df}) = ${f((R.r2) / ((1 - R.r2) / df), 3)}<br>
      df₁ = ${k}, df₂ = ${df} &nbsp;·&nbsp; critical F at α = ${p.a}: <span class="r">${f(Fc, 3)}</span> &nbsp;·&nbsp; p = ${fp(pF)} &nbsp;${verdict(F > Fc)}<br>
      √F = ${f(Math.sqrt(F), 3)} = |t| on the slope (${f(Math.abs(R.t[1]), 3)}): <span class="m">with one regressor the F-test and the t-test are identical.</span>`;
    const t1 = R.rmse ** 2, t2 = t1 / n, t3 = t1 * (p.xs - xb) ** 2 / SSTx, seP = Math.sqrt(t1 + t2 + t3), seM = Math.sqrt(t2 + t3), tc = L.tcrit(df, 0.05);
    const yh = R.b[0] + R.b[1] * p.xs;
    $("a-pcalc").innerHTML = `ŷ* = β̂₀ + β̂₁·x* = ${f(R.b[0], 3)} ${sgn(R.b[1], 3)} × ${f(p.xs, 2)} = <span class="l">${f(yh, 3)}</span><br>
      se(pred) = σ̂·√[1 + 1/n + (x* − x̄)²/SSTₓ] = ${f(R.rmse, 3)} × √[1 + 1/${n} + (${f(p.xs, 2)} − ${f(xb, 2)})²/${f(SSTx, 2)}] = <span class="l">${f(seP, 3)}</span><br>
      Var(pred) = σ̂² + σ̂²/n + σ̂²(x* − x̄)²/SSTₓ = ${f(t1, 2)} + ${f(t2, 2)} + ${f(t3, 2)}<br>
      95% interval for the new observation: ${f(yh, 2)} ± ${f(tc, 3)} × ${f(seP, 3)} = <span class="l">[${f(yh - tc * seP, 2)}, ${f(yh + tc * seP, 2)}]</span><br>
      <span class="m">95% CI for the mean E[y | x*] drops the σ̂² term: [${f(yh - tc * seM, 2)}, ${f(yh + tc * seM, 2)}]</span>`;
    this.last = { p, x, y, R, xb, SSTx, F, Fc, df, t1, t2, t3, tc, yh, seP };
    $("a-stata").textContent = [". regress y x", "", L.stataOut(R, "y", ["x"]), "",
      `.                                // F = MS Model / MS Residual = ${f(MSE, 2)} / ${f(MSR, 2)} = ${f(F, 2)} = t² = ${f(R.t[1] ** 2, 2)}`,
      `. margins, at(x = ${f(p.xs, 2)})            // ŷ* = ${f(yh, 3)}, 95% CI for the mean [${f(yh - tc * seM, 2)}, ${f(yh + tc * seM, 2)}]`,
      ". predict sef, stdf               // se for a new observation at each x",
      `.                                // at x* = ${f(p.xs, 2)}: se(pred) = ${f(seP, 3)}, interval [${f(yh - tc * seP, 2)}, ${f(yh + tc * seP, 2)}]`].join("\n");
    this.draw();
  },
  draw() {
    if (!this.last || !visible($("a-cvFit"))) return;
    const { p, x, y, R, xb, SSTx, F, Fc, df, t1, t2, t3, tc, yh, seP } = this.last, s2 = R.rmse ** 2, n = x.length;
    const fit = v => R.b[0] + R.b[1] * v, vm = v => s2 / n + s2 * (v - xb) ** 2 / SSTx;
    let P = L.chart($("a-cvFit"), L.range([x], 0.06, [p.xs]), L.range([y], 0.25), { xlab: "x", ylab: "y" });
    const lc = css("--long");
    L.band(P, v => fit(v) - tc * Math.sqrt(s2 + vm(v)), v => fit(v) + tc * Math.sqrt(s2 + vm(v)), L.alpha(lc, 0.12));
    L.band(P, v => fit(v) - tc * Math.sqrt(vm(v)), v => fit(v) + tc * Math.sqrt(vm(v)), L.alpha(lc, 0.35));
    L.dots(P, x, y, css("--dot"), { alpha: 0.8 });
    L.curve(P, fit, lc, { N: 2 });
    L.vline(P, p.xs, css("--short"), { width: 1.5, dash: [4, 3], label: "x*" });
    L.vline(P, xb, css("--muted"), { width: 1, dash: [2, 3], label: "x̄", row: 1 });
    const c = P.ctx; c.strokeStyle = css("--short"); c.lineWidth = 4; c.beginPath(); c.moveTo(P.X(p.xs), P.Y(yh - tc * seP)); c.lineTo(P.X(p.xs), P.Y(yh + tc * seP)); c.stroke();
    c.fillStyle = css("--short"); c.beginPath(); c.arc(P.X(p.xs), P.Y(yh), 5, 0, 7); c.fill();
    // F distribution
    const fmax = Math.max(8, Fc * 1.8, Math.min(F * 1.15, 60)), fpdf = v => L.Fpdf(Math.max(v, 0.02), 1, df);
    P = L.chart($("a-cvF"), [0, fmax], [0, Math.min(1.6, fpdf(0.15)) * 1.05], { xlab: `F under H₀ (1, ${df})`, ylab: "density" });
    L.area(P, fpdf, Fc, fmax, L.alpha(css("--reject"), 0.35)); L.curve(P, fpdf, css("--ink"), { width: 2 });
    L.vline(P, Fc, css("--reject"), { width: 1.2, dash: [3, 3], label: "critical " + f(Fc, 2), row: 1 });
    if (F <= fmax) L.vline(P, F, lc, { width: 2.5, label: "F = " + f(F, 2) }); else L.label(P, `F = ${f(F, 1)} (off the chart →)`, P.w - P.m.r, P.m.t + 2, lc, "right");
    // variance decomposition bar
    const tot = t1 + t2 + t3;
    P = L.chart($("a-cvVar"), [0, tot], [0, 1], { noY: true, xlab: "Var(pred) = σ̂² + σ̂²/n + σ̂²(x* − x̄)²/SSTₓ", nx: 4 });
    let acc = 0; const h0 = P.Y(0.78), h1 = P.Y(0.22);
    for (const [v, col] of [[t1, css("--muted")], [t2, css("--short")], [t3, lc]]) { P.ctx.fillStyle = col; P.ctx.fillRect(P.X(acc), h0, P.X(acc + v) - P.X(acc), h1 - h0); acc += v; }
  }
};
wire("anova", anova, ["a-b1", "a-sig", "a-n", "a-a", "a-xs"], "a");

// =====================================================================
// Topic TOC, resizing, theme
// =====================================================================
// only tabs whose TOC entry, pane and module all exist, so a stale index.html cannot freeze the page
const keys = ["ls", "ovb", "vif", "ci", "anova", "inf", "jf", "logs", "form", "dum", "het", "bin", "ts", "pan"].filter(k => $("toc-" + k) && $("pane-" + k) && modules[k]);
const btns = keys.map(k => $("toc-" + k));
keys.forEach((k, i) => {                       // pane heading from the TOC entry
  const b = btns[i], chap = b.closest(".chap"), h = document.createElement("h2");
  h.className = "pane-title"; h.innerHTML = `<span class="eyebrow">${chap.querySelector(".cht").textContent}</span>${b.innerHTML}`;
  $("pane-" + k).prepend(h);
});
let active = "ls";
function show(k) {
  if (!keys.includes(k)) k = keys[0]; active = k;
  keys.forEach((kk, i) => { const on = kk === k; if (on) btns[i].setAttribute("aria-current", "page"); else btns[i].removeAttribute("aria-current"); $("pane-" + kk).hidden = !on; });
  try { localStorage.setItem("olsSandboxTab", k); } catch (e) {}
  try { history.replaceState(null, "", "#" + k); } catch (e) {}
  if (!modules[k].last) modules[k].render(); else modules[k].draw();
}
btns.forEach((b, i) => b.addEventListener("click", () => {
  show(keys[i]);
  if (window.matchMedia("(max-width: 1180px)").matches) $("pane-" + keys[i]).scrollIntoView({ block: "start" });
}));
document.querySelectorAll("[data-goto]").forEach(el => el.addEventListener("click", () => { show(el.dataset.goto); window.scrollTo(0, 0); }));
const redraw = () => modules[active] && modules[active].draw();
let raf = 0; const soon = () => { cancelAnimationFrame(raf); raf = requestAnimationFrame(redraw); };
const ro = new ResizeObserver(soon); document.querySelectorAll(".pane main").forEach(el => ro.observe(el));
matchMedia("(prefers-color-scheme: dark)").addEventListener("change", soon);
new MutationObserver(soon).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
if (document.fonts && document.fonts.ready) document.fonts.ready.then(soon);

// discrete sliders (sample size): show the mapped value next to the label
document.querySelectorAll("input[data-vals]").forEach(el => {
  const out = $(el.id + "o"), upd = () => { if (out) out.textContent = num(el.id); };
  el.addEventListener("input", upd); upd();
});

// true-model line: split "a · b · c" into separate items that wrap as whole units instead of scrolling
const fmtDgp = el => {
  if (!el.innerHTML || el.querySelector(".dgi")) return;
  el.innerHTML = el.innerHTML.split(/\s*&nbsp;·&nbsp;\s*/).map(s => `<span class="dgi">${s}</span>`).join("");
};
document.querySelectorAll(".dgp").forEach(el => new MutationObserver(() => fmtDgp(el)).observe(el, { childList: true }));

let start = (location.hash || "").replace("#", "");
if (!modules[start]) { try { start = localStorage.getItem("olsSandboxTab") || "ls"; } catch (e) { start = "ls"; } }
show(modules[start] ? start : "ls");
})();
