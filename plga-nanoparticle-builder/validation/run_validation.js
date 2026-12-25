#!/usr/bin/env node
/*
 * Validation: does the builder's drug–polymer interaction energy reproduce a
 * published miscibility ordering?
 *
 * Benchmark — Dalvi et al., J Mater Sci Mater Med (2021) 32:112,
 * "Influence of lactide vs glycolide composition of poly(lactic-co-glycolic
 * acid) polymers on encapsulation of hydrophobic molecules: molecular dynamics
 * and formulation studies".  PMC8484083.
 *
 * They computed Flory–Huggins χ (Materials Studio Blends, 10^6 pair
 * configurations, 298 K) for coumarin-6 against PGA, PLGA 25:75, 50:50, 75:25
 * and PLA at 25-, 50- and 100-mer.  Lower χ = better miscibility.  Published
 * ordering, best to worst:
 *
 *     PLGA 50:50  ≥  PLGA 25:75  >  PGA  >  PLGA 75:25  ≈  PLA
 *
 * and χ rose with chain length, i.e. shorter chains were more compatible.
 *
 * This script mirrors their setup as closely as the builder allows — one
 * polymer chain, one drug molecule, matched degrees of polymerisation — and
 * ranks the compositions by interaction energy per drug heavy atom (more
 * negative = stronger interaction).  It then reports whether the ranking
 * agrees with the published one.
 *
 *   node run_validation.js [--mol path.sdf] [--seeds N] [--steps N]
 */
const { chromium } = require('playwright');
const path = require('path');
const fs = require('fs');

const args = process.argv.slice(2);
const opt = (k, d) => { const i = args.indexOf(k); return i >= 0 ? args[i + 1] : d; };
const MOL   = opt('--mol', null);
const SEEDS = parseInt(opt('--seeds', '8'), 10);
const STEPS = parseInt(opt('--steps', '1500'), 10);
const PAGE  = opt('--page', path.resolve(__dirname, '..', 'index.html'));

// % lactide → the paper's labels
const COMPOSITIONS = [
  { lactide:   0, label: 'PGA        (0:100)' },
  { lactide:  25, label: 'PLGA 25:75' },
  { lactide:  50, label: 'PLGA 50:50' },
  { lactide:  75, label: 'PLGA 75:25' },
  { lactide: 100, label: 'PLA      (100:0)' },
];
const DPS = [25, 50];

// published ranking, best first (ties as arrays)
const PUBLISHED = [[50], [25], [0], [75, 100]];

const mean = a => a.reduce((x, y) => x + y, 0) / a.length;
const sd = a => { const m = mean(a); return Math.sqrt(a.reduce((s,v)=>s+(v-m)**2,0)/(a.length-1)); };
const se = a => sd(a) / Math.sqrt(a.length);

(async () => {
  if (!fs.existsSync(PAGE)) { console.error('cannot find the builder at ' + PAGE); process.exit(1); }
  const browser = await chromium.launch({ args: ['--no-sandbox'] });
  const page = await browser.newPage({ viewport: { width: 1100, height: 760 } });
  const errors = [];
  page.on('pageerror', e => errors.push(e.message));
  await page.goto('file://' + PAGE);
  await page.waitForTimeout(2500);

  let molName = await page.evaluate(() => DRUG.label);
  if (MOL) {
    await page.setInputFiles('#drugFile', path.resolve(MOL));
    await page.waitForTimeout(2500);
    molName = await page.evaluate(() => DRUG.label);
  }
  const drugInfo = await page.evaluate(() => ({ n: DRUG.n, mw: DRUG.mw, rot: DRUG.rot.length }));

  console.log('Validation against Dalvi et al. 2021 (PMC8484083)');
  console.log('='.repeat(78));
  console.log(`molecule      ${molName}  (${drugInfo.n} heavy atoms, M = ${drugInfo.mw.toFixed(2)})`);
  console.log(`protocol      1 chain + 1 molecule, ${SEEDS} seeds, ${STEPS} relaxation steps`);
  console.log(`measured      non-bonded drug–polymer energy per drug heavy atom`);
  console.log(`              (more negative = stronger interaction = better compatibility)`);
  if (MOL === null) console.log('NOTE          not coumarin-6: the published ordering is for coumarin-6');
  console.log('');

  const results = {};
  for (const dp of DPS) {
    results[dp] = [];
    for (const comp of COMPOSITIONS) {
      const vals = [];
      for (let s = 0; s < SEEDS; s++) {
        const e = await page.evaluate(async ([lactide, dp, seed, steps]) => {
          params.mode = 'np'; params.ratio = lactide; params.dp = dp;
          params.chains = 1; params.drugs = 1; params.radius = 20;
          params.placement = 'core'; params.seed = seed;
          buildSystem();
          for (let i = 0; i < steps; i++) relaxStep();
          const ie = interactionEnergy();
          return ie ? ie.perDrugAtom : null;
        }, [comp.lactide, dp, 1000 + s * 37, STEPS]);
        if (e !== null) vals.push(e);
      }
      results[dp].push({ ...comp, mean: mean(vals), sd: sd(vals), se: se(vals), vals, n: vals.length });
    }
  }

  let allAgree = true;
  for (const dp of DPS) {
    console.log(`${dp}-mer chains`);
    console.log('-'.repeat(78));
    console.log('  composition          energy/drug atom   std err    spread      rank');
    const rows = results[dp].slice().sort((a, b) => a.mean - b.mean);
    const rank = new Map(rows.map((r, i) => [r.lactide, i + 1]));
    for (const r of results[dp])
      console.log(`  ${r.label.padEnd(20)} ${r.mean.toFixed(4).padStart(9)}   ±${r.se.toFixed(4)}` +
                  `   sd ${r.sd.toFixed(3)}      ${rank.get(r.lactide)}`);

    // Is the best composition actually separated from the runner-up, or is the
    // ordering noise? Welch's t on the top two.
    const a = rows[0], b = rows[1];
    const tstat = Math.abs(a.mean - b.mean) / Math.sqrt(a.se ** 2 + b.se ** 2);
    const separated = tstat > 2;
    console.log('');
    console.log(`  best vs runner-up  ${a.label.trim()} vs ${b.label.trim()}: ` +
                `Δ=${Math.abs(a.mean-b.mean).toFixed(4)}, t=${tstat.toFixed(2)} ` +
                `-> ${separated ? 'separated' : 'WITHIN NOISE'}`);

    // How many replicas per composition would it take to resolve these gaps?
    // Two-sample separation at |t| > 2 needs n > 8 s^2 / delta^2.
    const w = rows[rows.length - 1];
    const pooled = Math.sqrt(mean(rows.map(r => r.sd ** 2)));
    const need = d => Math.ceil(8 * pooled ** 2 / d ** 2);
    console.log(`  pooled sd ${pooled.toFixed(3)} across compositions`);
    console.log(`  replicas needed to resolve best vs worst  (Δ=${Math.abs(a.mean-w.mean).toFixed(4)}): ` +
                `n ≈ ${need(Math.abs(a.mean - w.mean))} per composition`);
    console.log(`  replicas needed to resolve adjacent ranks (Δ=${Math.abs(a.mean-b.mean).toFixed(4)}): ` +
                `n ≈ ${need(Math.abs(a.mean - b.mean))} per composition`);
    const got = rows.map(r => r.lactide);
    const want = PUBLISHED.flat();
    const bestMatches = got[0] === 50;
    const worstMatches = got[got.length - 1] === 100 || got[got.length - 1] === 75;
    const glycolideBeatsLactide =
      rank.get(25) < rank.get(75) && rank.get(0) < rank.get(100);
    console.log('');
    console.log(`  ranking here      ${got.join(' > ')}  (% lactide, best first)`);
    console.log(`  published         ${want.join(' > ')}`);
    console.log(`  50:50 optimum?    ${bestMatches ? 'yes' : 'NO'}`);
    console.log(`  PLA/75:25 worst?  ${worstMatches ? 'yes' : 'NO'}`);
    console.log(`  glycolide-rich beats lactide-rich?  ${glycolideBeatsLactide ? 'yes' : 'NO'}`);
    if (!(bestMatches && worstMatches && glycolideBeatsLactide && separated)) allAgree = false;
    console.log('');
  }

  console.log('chain-length trend');
  console.log('-'.repeat(78));
  console.log('  The paper finds shorter chains more compatible (χ rises with chain length).');
  console.log('  That comparison CANNOT be made with this measurement. Flory–Huggins χ is an');
  console.log('  intensive quantity built from the mixing energies of pure components; the');
  console.log('  interaction energy here is extensive in polymer size, so a longer chain gives');
  console.log('  a larger magnitude for purely geometric reasons. Reported for completeness,');
  console.log('  not as agreement or disagreement:');
  console.log(`    mean over compositions, 25-mer  ${mean(results[25].map(r=>r.mean)).toFixed(4)}`);
  console.log(`    mean over compositions, 50-mer  ${mean(results[50].map(r=>r.mean)).toFixed(4)}`);
  console.log('');
  console.log('='.repeat(78));
  console.log(allAgree ? 'VERDICT: ordering reproduced' : 'VERDICT: ordering NOT reproduced');
  if (errors.length) console.log('page errors: ' + errors.join(' | '));
  await browser.close();
  process.exit(0);
})();
