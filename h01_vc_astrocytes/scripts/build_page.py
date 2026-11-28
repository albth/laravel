import base64, struct

def emb(p):
    d = open(p, 'rb').read()
    assert d[:8] == b'\x89PNG\r\n\x1a\n' and d[12:16] == b'IHDR', p
    w, h = struct.unpack('>II', d[16:24])
    return base64.b64encode(d).decode(), w, h

f1, w1, h1 = emb('Fig1_h01_simple.png')
f2, w2, h2 = emb('Fig2_compare_simple.png')

page = f'''<title>The Human vc-Astrocyte</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500;600&family=IBM+Plex+Sans:wght@400;500;600&family=Newsreader:opsz,wght@6..72,400;6..72,600;6..72,700&display=swap">
<style>
:root{{
  --bg:#f4f5f3; --paper:#fff; --ink:#15181c; --muted:#5c6572; --faint:#8a929d;
  --rule:#d9dde1; --soft:#eceef0; --accent:#c3561f; --mouse:#2a78d6; --human:#eb6834;
  --serif:"Newsreader",Georgia,serif; --sans:"IBM Plex Sans",system-ui,sans-serif;
  --mono:"IBM Plex Mono",ui-monospace,Menlo,monospace;
}}
@media (prefers-color-scheme:dark){{:root:not([data-theme="light"]){{color-scheme:dark;
  --bg:#121417; --paper:#1a1d22; --ink:#e8eaed; --muted:#a2abb6; --faint:#767f8b;
  --rule:#2b3038; --soft:#21252b; --accent:#f08a4f; --mouse:#5a9ae8; --human:#ff9a5c;}}}}
:root[data-theme="dark"]{{color-scheme:dark;
  --bg:#121417; --paper:#1a1d22; --ink:#e8eaed; --muted:#a2abb6; --faint:#767f8b;
  --rule:#2b3038; --soft:#21252b; --accent:#f08a4f; --mouse:#5a9ae8; --human:#ff9a5c;}}
body{{background:var(--bg);color:var(--ink);font:16px/1.62 var(--sans)}}
.wrap{{max-width:1060px;margin:0 auto;padding-inline:20px;padding-block:44px 90px;display:grid;gap:52px}}
.prose{{max-width:700px}}
header{{display:grid;gap:12px;max-width:820px}}
.eyebrow{{font:600 11.5px/1.2 var(--mono);letter-spacing:.11em;text-transform:uppercase;color:var(--accent)}}
h1{{font:700 clamp(30px,5vw,46px)/1.07 var(--serif);margin:0;letter-spacing:-.015em;text-wrap:balance}}
h2{{font:600 26px/1.2 var(--serif);margin:0 0 8px;text-wrap:balance}}
h3{{font:600 16px/1.3 var(--sans);margin:0 0 6px}}
p{{margin:0 0 13px}} .lede{{font-size:18.5px;color:var(--muted);margin:0}}
section{{display:grid;gap:18px}}
figure{{margin:0;display:grid;gap:10px}}
figure img{{width:100%;height:auto;border:1px solid var(--rule);border-radius:7px;background:#fff}}
figcaption{{font-size:13.5px;color:var(--muted);max-width:860px;line-height:1.55}}
.two{{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:18px;align-items:start}}
.card{{background:var(--paper);border:1px solid var(--rule);border-radius:7px;padding:18px 20px;display:grid;gap:8px;align-content:start}}
.card.keep{{border-top:3px solid var(--mouse)}} .card.cut{{border-top:3px solid var(--human)}}
.tag{{font:600 11.5px/1.2 var(--mono);letter-spacing:.09em;text-transform:uppercase}}
.keep .tag{{color:var(--mouse)}} .cut .tag{{color:var(--human)}}
ul{{margin:0;padding-left:18px}} li{{margin:6px 0}}
.script{{background:var(--paper);border:1px solid var(--rule);border-left:3px solid var(--accent);
  border-radius:0 7px 7px 0;padding:20px 24px;max-width:820px}}
.script p{{margin:0 0 12px;font-size:16.5px;line-height:1.72}}
.script p:last-child{{margin:0}}
.script .cue{{font:600 11px/1.2 var(--mono);letter-spacing:.1em;text-transform:uppercase;color:var(--faint);
  display:block;margin:0 0 10px}}
.beat{{color:var(--accent);font-weight:600}}
.callout{{border-left:3px solid var(--accent);background:var(--paper);border-top:1px solid var(--rule);
  border-right:1px solid var(--rule);border-bottom:1px solid var(--rule);padding:16px 20px;border-radius:0 7px 7px 0;max-width:840px}}
.callout p:last-child{{margin:0}} .callout h3{{color:var(--accent)}}
table{{border-collapse:collapse;width:100%;font-size:14px;font-variant-numeric:tabular-nums}}
th,td{{text-align:left;padding:9px 11px;border-bottom:1px solid var(--rule);vertical-align:top}}
th{{font:600 11.5px/1.3 var(--mono);letter-spacing:.05em;text-transform:uppercase;color:var(--muted)}}
td.n{{font-family:var(--mono);font-size:13px}}
.tablewrap{{overflow-x:auto;background:var(--paper);border:1px solid var(--rule);border-radius:7px}}
ol.steps{{counter-reset:s;list-style:none;padding:0;margin:0;display:grid;gap:14px;max-width:840px}}
ol.steps li{{counter-increment:s;display:grid;grid-template-columns:30px 1fr;gap:14px;margin:0}}
ol.steps li::before{{content:counter(s);font:700 18px/1 var(--serif);color:var(--accent);padding-top:3px}}
ol.steps b{{display:block;margin-bottom:2px}}
a{{color:var(--accent)}}
.warn{{background:var(--soft);border-radius:6px;padding:12px 16px;font-size:14.5px}}
.src{{font-size:12.5px;color:var(--faint)}}
</style>

<div class="wrap">
<header>
  <div class="eyebrow">H01 human temporal cortex · 34,422 cell bodies · vs MICrONS mouse</div>
  <h1>The human vc-astrocyte</h1>
  <p class="lede">Two figures carrying one sentence each, a script for saying them out loud, and an honest account of what the numbers do and do not support.</p>
</header>

<section>
  <div class="prose">
    <h2>What each figure has to say</h2>
    <p>Everything below comes from the released H01 segmentations, not from anything hand-drawn. Each figure answers one question; anything that does not serve that question has been cut.</p>
  </div>
  <div class="two">
    <div class="card keep">
      <div class="tag">Figure 1 must say</div>
      <h3>"A cell body is either on a vessel or it is not — and about 5% are."</h3>
      <ul>
        <li><b>Keep:</b> the distance distribution. The near-empty 1–2 µm band is the actual evidence that this is a category, not a tail of a continuum.</li>
        <li><b>Keep:</b> observed vs chance per cell class. Raw rates alone are uninterpretable because they track cell-body size.</li>
        <li><b>Keep:</b> the layer breakdown — it shows the phenotype is not an artefact of one region.</li>
      </ul>
    </div>
    <div class="card cut">
      <div class="tag">Figure 1 should drop</div>
      <h3>Things that look like results but aren't</h3>
      <ul>
        <li><b>The wall-based contact rate (83%).</b> Retracted — see below. It must not appear anywhere.</li>
        <li><b>Raw rank order of cell types.</b> Microglia out-contact astrocytes simply by being small; without the chance model this misleads.</li>
        <li><b>Per-cell endfoot counts.</b> Only two cells were reconstructed in that detail; it cannot carry a population claim.</li>
      </ul>
    </div>
  </div>
  <div class="two">
    <div class="card keep">
      <div class="tag">Figure 2 must say</div>
      <h3>"The same share of astrocytes does this in human and mouse."</h3>
      <ul>
        <li><b>Keep:</b> observed and chance side by side for both species. The equality of the observed bars is the finding.</li>
        <li><b>Keep:</b> the per-class comparison, with the caveat stated on the figure rather than buried.</li>
      </ul>
    </div>
    <div class="card cut">
      <div class="tag">Figure 2 should drop</div>
      <h3>The specificity ratios</h3>
      <ul>
        <li><b>"Astrocyte ÷ pyramidal enrichment"</b> was in an earlier draft. It is a ratio of ratios resting on the weakest part of the analysis, and it reads as a result when it is really a caveat. Say it in words instead.</li>
      </ul>
    </div>
  </div>
</section>

<section>
  <h2>Figure 1 — the human result</h2>
  <figure>
    <img src="data:image/png;base64,{f1}" width="{w1}" height="{h1}" alt="Three panels: the distribution of astrocyte cell-body to vessel distances showing a spike at zero and a near-empty one-to-two micron band; observed versus chance contact rates for five cell classes; and the percentage of vessel-coupled astrocytes per cortical layer.">
    <figcaption>All 4,278 astrocytes measured, out of 34,422 typed cell bodies. Vessel = the released lumen segmentation, not the mask class that absorbs the endfoot sheath. Panel <b>b</b> uses a 1 µm threshold so it is directly comparable with the mouse data; panels <b>a</b> and <b>c</b> use 2 µm, roughly the vessel wall thickness.</figcaption>
  </figure>
  <div class="script">
    <span class="cue">Script · about 70 seconds</span>
    <p>The question is whether an astrocyte cell body sitting on a blood vessel is a real category of cell, or just the near end of a continuum.</p>
    <p><span class="beat">Panel a.</span> Here is the distance from every astrocyte cell body in the volume to the nearest vessel lumen. There is a spike at zero, then almost nothing between one and two microns, and then a broad population centred around fifteen. That empty band is the important part. If this were a continuum you would see cells at every distance. Instead a cell body is either pressed against the vessel wall or it is several microns away — about five per cent are in the first group.</p>
    <p><span class="beat">Panel b.</span> Now, is that five per cent more than you would get by chance? You cannot answer that by comparing cell types directly, because a big pyramidal cell body has three times the surface of an astrocyte and bumps into more things. So instead we take each real cell body, keep its exact shape, and drop it at random positions in its own piece of tissue. Astrocytes come out four times above chance. Microglia and oligodendrocytes are higher still — they are small, they sit right on the vessel wall, and some of those may be perivascular cells that the classifier has lumped in.</p>
    <p><span class="beat">Panel c.</span> And it is not a quirk of one region. Vessel-coupled astrocytes turn up in every cortical layer and in white matter, most commonly in layer five at nearly nine per cent, least in layer one.</p>
    <p>So: a real population, a minority one, present throughout the cortex.</p>
  </div>
</section>

<section>
  <h2>Figure 2 — human against mouse</h2>
  <figure>
    <img src="data:image/png;base64,{f2}" width="{w2}" height="{h2}" alt="Two panels: observed and chance contact rates for astrocytes in mouse and human, showing nearly equal observed bars but a lower chance bar in human; and a per-cell-class comparison of enrichment in both species on a log scale.">
    <figcaption>Mouse numbers are the published MICrONS run: nucleus-surface-to-lumen, 7,390 astrocytes. Human is cell-body-surface-to-lumen, 500 astrocytes in the chance model out of 34,422 cells measured. Both use the same chance model — 10–40 µm random rigid displacements of the real shape.</figcaption>
  </figure>
  <div class="script">
    <span class="cue">Script · about 65 seconds</span>
    <p><span class="beat">Panel a.</span> The headline is the pair of coloured bars. Five point six per cent of mouse astrocytes have their cell body on a vessel; in human it is five point four. Essentially the same fraction, in two brains that differ by three orders of magnitude in size.</p>
    <p>What differs is the grey bars — chance. Human cortex is less densely vascularised, so a randomly placed cell body is less likely to land on a vessel: one point three per cent against two point two. Same numerator, smaller denominator, so the enrichment is higher in human — four times above chance rather than two and a half.</p>
    <p>And the comparison is conservative in the direction that matters. The mouse measurement was nucleus-to-vessel; ours is cell-body-to-vessel. The nucleus sits inside the cell body, so the mouse test is the harder one to pass. Measured identically, the human number would come down, not up.</p>
    <p><span class="beat">Panel b.</span> Across cell types, glia beat chance in both species. But here is what does not replicate, and I would say it before anyone asks: in mouse, neurons fell <i>below</i> chance, so the effect was specifically about astrocytes. In human, every class sits above chance, including pyramidal cells. I do not think that is biology — it is the chance model. Neither version forbids dropping a cell body on top of another cell body; it only forbids dropping it on a vessel. Human cortex has far more neuropil per cell, so there are many more positions a real cell body could never occupy. That inflates everything. Read the human neuron points as an upper bound, and the astrocyte-specificity claim as unproven here.</p>
  </div>
</section>

<section>
  <div class="prose">
    <h2>How the measurement works</h2>
    <p>Five steps, no modelling of anything that was not segmented.</p>
  </div>
  <ol class="steps">
    <li><div><b>Take the released cell bodies and their types.</b> H01 ships a table of 49,379 cell bodies with type and cortical layer. It is not advertised on the data page but it is the key file, and its ids match the cell-body segmentation exactly.</div></li>
    <li><div><b>Take the released vessel lumen.</b> Not the "blood vessel" mask class — see the warning below.</div></li>
    <li><div><b>Measure surface to surface.</b> For each cell body, the shortest distance from any point on its surface to any point on a vessel surface. No centroids, no sphere approximations.</div></li>
    <li><div><b>Build chance from the same shapes.</b> Each real cell body is picked up, kept exactly as it is, and dropped at 50 random positions 10–40 µm away in its own tissue, rejecting any placement that overlaps a vessel. The fraction of those placements that score as contact is that cell's chance rate. This controls for cell size, cell shape, and local vessel density all at once.</div></li>
    <li><div><b>Compare.</b> Observed ÷ chance, with confidence intervals bootstrapped across cells.</div></li>
  </ol>
  <div class="warn"><b>The one thing that has to be got right.</b> H01's <span style="font-family:var(--mono)">masking</span> layer has a blood-vessel class, and using it is the obvious move. It gives 83% of astrocytes in contact — and it is an artefact. At astrocyte contact sites, 61% of those "vessel" voxels are labelled <i>astrocyte</i> by H01's own subcompartment model, and only 2 of 60 sites had any real lumen within 2.5 µm. The mask absorbs the perivascular endfoot sheath, so astrocytes score as touching a vessel because their own membrane has been called vessel. Any analysis built on that class is circular. Use the lumen segmentation.</div>
</section>

<section>
  <div class="prose">
    <h2>The numbers</h2>
  </div>
  <div class="tablewrap"><table>
    <thead><tr><th>cell class</th><th>n</th><th>observed</th><th>chance</th><th>enrichment</th><th>95% CI</th></tr></thead>
    <tbody>
      <tr><td>microglia / OPC</td><td class="n">500</td><td class="n">20.00%</td><td class="n">1.13%</td><td class="n">17.7×</td><td class="n">14.6–21.0</td></tr>
      <tr><td>oligodendrocyte</td><td class="n">500</td><td class="n">13.40%</td><td class="n">0.91%</td><td class="n">14.8×</td><td class="n">11.4–18.6</td></tr>
      <tr><td><b>astrocyte</b></td><td class="n">500</td><td class="n"><b>5.40%</b></td><td class="n"><b>1.34%</b></td><td class="n"><b>4.0×</b></td><td class="n">2.6–5.6</td></tr>
      <tr><td>pyramidal</td><td class="n">500</td><td class="n">5.00%</td><td class="n">1.78%</td><td class="n">2.8×</td><td class="n">1.8–4.0</td></tr>
      <tr><td>interneuron</td><td class="n">500</td><td class="n">3.00%</td><td class="n">1.32%</td><td class="n">2.3×</td><td class="n">1.2–3.5</td></tr>
    </tbody>
  </table></div>
  <p class="src">Chance rises with cell-body surface — pyramidal 1.78% &gt; astrocyte 1.34% &gt; microglia 1.13%, tracking their 4,369 / 2,175 / 369 surface voxels. That monotonic relationship is the check that the chance model is behaving; an earlier version that sampled a fixed number of surface points per cell flattened it and had to be rebuilt.</p>
</section>

<section>
  <div class="prose">
    <h2>What is solid, and what is not</h2>
  </div>
  <div class="two">
    <div class="card keep">
      <div class="tag">Will hold up</div>
      <ul>
        <li><b>The phenotype exists in human and is bimodal.</b> 34,422 cell bodies, verified against raw EM.</li>
        <li><b>Astrocytes are ~4× above chance</b>, and the chance model passes its own sanity check.</li>
        <li><b>The same fraction as mouse</b>, by a measurement that is conservative in the right direction.</li>
        <li><b>Present in every layer and in white matter.</b></li>
      </ul>
    </div>
    <div class="card cut">
      <div class="tag">Do not claim yet</div>
      <ul>
        <li><b>That it is astrocyte-specific in human.</b> The chance model lets cell bodies land where no cell body could sit. Fix: forbid overlap with other cell bodies, then re-run.</li>
        <li><b>The oligodendrocyte and microglia numbers.</b> 14.8× and 17.7× against 1.9× and 6.8× in mouse — either a real species difference or those classes are absorbing perivascular macrophages and pericytes.</li>
        <li><b>Anything about endfeet at population scale.</b> Two cells is an illustration, not a statistic.</li>
      </ul>
    </div>
  </div>
  <div class="callout">
    <h3>Coverage</h3>
    <p>47 of 117 tiles are measured, about 70% of the volume, and the chance model spans y = 346–1920 µm — layer 1 through roughly layer 5. Layer 6 and white matter appear in the observed data but not in the chance model. Distances are measured on a 512 nm grid, so the floor is 320 nm; every vessel-coupled astrocyte reads exactly that floor, which is why they are described as touching rather than near.</p>
  </div>
</section>

</div>'''
open('h01_vc_astrocyte.html', 'w').write(page)
print('page written,', round(len(page) / 1024), 'KB')
