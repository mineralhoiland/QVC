# Standalone simulation suites

## TDVT Astrophysical Cosmos (`tdvt_astro_cosmos.html`)

Three-tab **cinematic** GPU environment (not a lab overlay). Full-viewport Painlevé-style Schwarzschild geodesics, volumetric Keplerian disk, dipole magnetosphere, and SGR pair fireball. Instruments are a side console; hide it for a clean view.

| Tab | Object | Physics |
|-----|--------|---------|
| A Magnetar / Superfluid | 1E 1547, 4U 0142+61 | Hopfion/vortex core, Adler birefringence, E_ind/E_c |
| B Accretion / Horizon | Sgr A*, M87*, Schwarzschild | Null geodesics, Kerr ISCO, photon ring, T_AH overlay |
| C Stellar / SGR Flare | SGR 1806−20 | Reconnection fireball, pair opacity, ejecta ~c/3 |

```bash
cd sim-suites/standalone
python3 -m http.server 8765
# http://localhost:8765/tdvt_astro_cosmos.html
```

Presets: 1E 1547.0−5408, 4U 0142+61, SGR 1806−20, Sgr A*, M87*, Schwarzschild, Sonic overlay, Millisecond gap.

---

## TDVT Spacetime Evolution (`tdvt_spacetime.html`)

Paper-faithful **time-evolving** GPU suite for Unified Hopfion Spacetime, Revision B. Four locked simulations only. S³ Clifford rotation visualizes the Hopf total space (not a tesseract ontology). Fractal $d_H$ is omitted. Holography is a 2+1D boundary overlay on the lattice tab.

| Tab | Paper | GPU field |
|-----|--------|-----------|
| Hopf S³ | §2 | Exact π(z₁,z₂), 4π fiber, linking |
| Acoustic BH | §4 | v_s=κ/(2πr), Unruh–Visser horizon |
| TEGR Torsion | §5 | S^r∼α_T Q/r², TA roton |
| Lattice / Boundary | §3 | BCC + 5 Goldstones + Q_H=1/N |

```bash
cd sim-suites/standalone
python3 -m http.server 8765
# http://localhost:8765/tdvt_spacetime.html
```

Default 524,288 points (slider to 1,048,576). Three.js additive GPU vertices + Babylon.js inset. Presets: Fiber lock, Linked Q=2, Sonic core, Torsion steer, BCC crystal, Hypersphere.

---

## TDVT Particle Lab (`tdvt_particle_lab.html`) — GPGPU playground

GPU computational + visual suite for the hopfion-crystal TDVT programme (Revision B).

- **Three.js** additive GPU points (default 524,288; up to 1,048,576)
- **GPUComputationRenderer** 1024² ping-pong position/velocity (field forces per world)
- **Babylon.js** inset of hull / horizon ring / torsion axis
- **Plotly** live analysis + sparkline time series
- Orbit camera, presets, Kick Field, Reseed GPGPU
- Claim chips: lock / prov / conj / analogue (`T_H` matching ≠ duality; Einstein not claimed)

| Tab | Physics |
|-----|---------|
| Hopfion Crystal | BCC tubes, VK binding, 5 Goldstones |
| Acoustic Horizon | Unruh–Visser, critical slowdown, T_H matching |
| Hypersphere / Vortices | S³→S² flow, linking, H-VTOR1 |
| TEGR Torsion | Weitzenböck T∝∇q_H, H-TEGR1 open |
| Quantum Geometry | Spec(G), fold, Hall step, D_s language |
| Lattice / Audit | CS Q_H=1/N, Bessel F, freeze badge |

```bash
cd sim-suites/standalone
python3 -m http.server 8765
# http://localhost:8765/tdvt_particle_lab.html
```

CDN required (importmap): three@0.175, Babylon, Plotly. Serve over http (not `file://`) so ES modules load.

---

## TABD · QVC Drive (`tabd_qvc_drive.html`)


Sci-fi GPU particle suite for the **TDVT Acoustic Bubble Drive** and **QVC** catalysis papers. Three.js renders up to 1,048,576 GPU points; Babylon.js drives the hull inset. Tabs: TABD bubble, hopfions, torsion, acoustic horizon, QVC catalysis, TDVT lattice. Locked numerics: ν₀ = 0.188 THz, Γ_Sch = 4.73×10⁸ Hz, fold δ_c = 0.182, Hall step e²/(2Nh). L3 GR-FTL is labeled open.

```bash
cd sim-suites/standalone
python3 -m http.server 8765
# http://localhost:8765/tabd_qvc_drive.html
```

Orbit drag · scroll zoom · sliders · presets · Nucleate / Reverse ŝ · live plots.

---

# TDVT Atlas (standalone)

Paper-structured interactive verification suite for **Unified Hopfion Spacetime, Revision B**.

**Not** a clone of the earlier Claude HTML labs. Those were used only as inspiration (GPU/interaction energy). This atlas follows the manuscript section order and locked math.

**File:** [`tdvt_atlas.html`](./tdvt_atlas.html)

## Open

```bash
cd sim-suites/standalone
python3 -m http.server 8765
# http://localhost:8765/tdvt_atlas.html
```

Or open the HTML file directly in a browser.

## Chapters (paper §§)

| Tab | Content |
|-----|---------|
| §2 Hopf | Exact π(z₁,z₂), linked fibers, Berry A/F |
| §2 VK/FN | Toroidal hopfion + E≥C\|Q\|^{3/4} |
| §3 Lattice | BCC + five Goldstone channels |
| §4 Metric | Unruh–Visser g_eff, horizon, g_tt(r) |
| §5 Torsion | Hopf-sourced axial torsion quiver |
| §6 Vacuum | F=ΣK₀(nx), Tier-C E_vac, freeze badge |
| §7 Fold | Saddle-node vs dashed BKT (rejected) |
| §8 Spec(G) | Democratic G heatmap + λ spectrum |

## Epistemic chips

- **lock** — Revision B / QVC lock  
- **prov** — provisional meV until vacuum freeze  
- **conj** — H-TEGR1 open  
- **contingent** — BKT only after vortex RG  
