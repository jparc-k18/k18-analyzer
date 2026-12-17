# K18 Geant4 tracking and missing-mass examples

## Reaction configuration set

The five generator-6381 reactions below have matching Geant4, K18, and S-2S
configurations. Run Geant4 from the `k18-geant4` repository and both tracking
stages from this repository.

| Tag | Reaction | Geant4 configuration | Analyzer configurations |
| --- | --- | --- | --- |
| `e90_cusp` | `d(K-,pi-)Sigma-N` cusp | `k18_6381_e90_cusp_example.conf` | `k18_6381_e90_cusp_{k18,s2s}.conf` |
| `e75_phase1_li7` | `7Li(K-,K+)7_XiH` | `k18_6381_e75_phase1_li7_example.conf` | `k18_6381_e75_phase1_li7_{k18,s2s}.conf` |
| `kpi_c12lambda` | `12C(K-,pi-)12_LambdaC` | `k18_6381_kpi_c12lambda_example.conf` | `k18_6381_kpi_c12lambda_{k18,s2s}.conf` |
| `kk_c12xibe` | `12C(K-,K+)12_XiBe` | `k18_6381_kk_c12xibe_example.conf` | `k18_6381_kk_c12xibe_{k18,s2s}.conf` |
| `pik_c12lambda` | `12C(pi+,K+)12_LambdaC` | `k18_6381_pik_c12lambda_example.conf` | `k18_6381_pik_c12lambda_{k18,s2s}.conf` |

Run Geant4 from `~/pro/k18-geant4` and tracking from `~/pro/k18-analyzer`.
All shipped upstream configs use repository-relative parameter paths or the
KEKCC field-map path. K18 configs use `K18TrackingConfigVersion: 2`, BC
smearing/fit resolution from DCGEO `Res`, and D2U `p_3rd` as primary momentum.
`config/k18_tracking_minimal.conf` is the sole minimal K18 template. The common
6380/6381 examples use the current E63 DCGEO and 1.4-GeV/c D2U release.
Reaction-specific settings are the five paired configurations in the table.
For pi+ at 1.4 GeV/c, use the 1.4-GeV/c matrix, not the old 1.2-GeV/c example.

Create a fresh output directory under `/gpfs/group/had/sks/Users/yhong`.
Keep all G4, tracking and analysis files on different canonical paths.
Check a copied config before running; do not reuse configs from another
coordinate convention or parameter release.

## Build and run

K18 tracking requires `K18TrackingConfigVersion: 2`. BC resolution is set only
by the positive `Res` values in DCGEO (mm), for both smearing and fit weights.
The former K18 `G4DC*` switches are rejected. See
[`config/README.k18_tracking.md`](../../config/README.k18_tracking.md) for the
minimal configuration and the offline migration tool. S-2S settings are separate.
After building, check a K18 configuration with
`bin/DstK18TrackingGeant4 --check-config path/to/k18.conf`.

Build the three stages with:

```sh
make -f Makefile.org bin/DstK18TrackingGeant4 \
  bin/DstS2sTrackingGeant4 bin/DstMissingMassGeant4
```

For example, run K18 and S-2S tracking on the same E90 generator ROOT file:

```sh
bin/DstK18TrackingGeant4 \
  runmanager/runlist/k18_6381_e90_cusp_k18.conf \
  e90_g4.root e90_k18.root
bin/DstS2sTrackingGeant4 \
  runmanager/runlist/k18_6381_e90_cusp_s2s.conf \
  e90_g4.root e90_s2s.root
```

Always keep G4, K18, S-2S, and analysis outputs on distinct canonical paths.
Before analysis, run the E63 stage validator:

```sh
python /path/to/k18-analyzer-e63/scripts/validate_mc_stage_contract.py \
  --g4 e90_g4.root --s2s e90_s2s.root
```

Generator 6380 is a beam-through sample and stops at tracking validation.
Generator 6381 also provides `ReactionBeamVertexTransport`,
`ReactionBeamVertex`, and `ReactionScat`, allowing the reconstructed missing
mass to be evaluated directly:

## `DstMissingMassGeant4` parameter presets

Use the following reaction-specific values with the common command below.
Masses are in GeV/c2, lengths in mm, density in g/cm3, and mean excitation
energy `I` in eV.

| Tag | beam/scat PDG | beam/scat mass | target mass | target geometry and material |
| --- | --- | --- | ---: | --- |
| `e90_cusp` | `-321/-211` | `0.493677/0.13957039` | `1.87561294257` | cylinder `R=27`, half-`Y=50`; `rho=0.169`, `I=19.2`, `Z/A=0.496524329692`; plane `Z=-5114` |
| `e75_phase1_li7` | `-321/321` | `0.493677/0.493677` | `6.533832826901` | slab `16.853932584`, `100x100`; `rho=0.534`, `I=40.0`, `Z/A=0.432214378331`; plane `Z=-5023.5` |
| `kpi_c12lambda` | `-321/-211` | `0.493677/0.13957039` | `11.174863235340` | C slab `5.555555556`, `200x100`; `rho=1.8`, `I=81.0`, `Z/A=0.499542086420`; plane `Z=-5023.5` |
| `kk_c12xibe` | `-321/321` | `0.493677/0.493677` | `11.174863235340` | C slab `52.0`, `200x100`; otherwise as above |
| `pik_c12lambda` | `211/321` | `0.13957039/0.493677` | `11.174863235340` | C slab `5.555555556`, `200x100`; otherwise as above |

```sh
bin/DstMissingMassGeant4 \
  --g4=TAG_g4.root --k18=TAG_k18.root --s2s=TAG_s2s.root \
  --root=TAG_missing.root --csv=TAG_missing.csv --label=TAG \
  --beam-pdg=BEAM_PDG --scat-pdg=SCAT_PDG \
  --beam-mass=BEAM_MASS --scat-mass=SCAT_MASS \
  --target-mass=TARGET_MASS --target-shape=slab \
  --target-thickness-mm=THICKNESS --target-density=DENSITY \
  --target-i-ev=I --target-z-over-a=Z_OVER_A \
  --target-size-x-mm=SIZE_X --target-size-y-mm=SIZE_Y \
  --target-plane-z-mm=TARGET_Z --target-z-margin-mm=0 \
  --theta-min-deg=2 --theta-max-deg=14
```

For E90, replace the slab geometry options with:

```text
--target-shape=cylinder --target-radius-mm=27
--target-half-length-y-mm=50 --target-thickness-mm=54
--target-size-x-mm=54 --target-size-y-mm=100
--target-plane-z-mm=-5114 --target-z-margin-mm=0
```

The validated E90 material budget additionally used a 0.25-mm Mylar target
cell and 0.25-mm G10 vacuum shell; pass the corresponding `--cell-*` and
`--vacuum-shell-*` options when reproducing that budget.

### Extra momentum smearing for resolution estimates

The MC is narrower than real data. In beam-through runs, `p_S2S/p_K18 - 1` has
these Gaussian-core FWHM values (10^-3), after a cubic mean in the BC and BFT
coordinates. The last column is the difference of squares:

| Beam momentum (GeV/c) | Data | MC | Extra sigma (MeV/c) |
| ---: | ---: | ---: | ---: |
| 0.922 | 2.466 | 1.641 | 0.72 |
| 1.212 | 1.791 | 1.040 | 0.75 |
| 1.414 | 1.548 | 0.921 | 0.75 |

The data were taken on 16–17 May 2025 (run 74885, 0.922 GeV/c),
16 May 2025 (run 74883, 1.212 GeV/c), and 26 January 2025
(run 72197, 1.414 GeV/c). Dates follow the run start and stop times in
JST. The archive label `2025apr` includes both May runs.

The cause of this difference is not identified, and it does not depend on the
momentum in this range. To estimate what a future setup would reach with the
present real-data performance, add it to the MC:

```sh
bin/DstMissingMassGeant4 --preset=TAG ... --extra-dp-mev=0.70
```

The value 0.70 comes from adding the term to a beam-through sample of the
generator-6380 example (25,000 events, FWHM 0.888 without the term) until the
width reached the 1.414 GeV/c data. It is smaller than the difference of squares
because the tails of the MC enter the core fit as the width grows.

The option adds a Gaussian to `p_3rd` and `pS2s` before the energy-loss
correction. Beam-through runs measure only the sum of the arms, so the variance
is split equally unless `--extra-dp-k18-fraction` says otherwise. Directions and
the event selection do not change. The default is 0, which leaves the output as
it was. This is an empirical term: it is not a detector response, and the value
is not fitted to any reaction peak. Above 1.41 GeV/c it is an extrapolation.
It reproduces beam-through runs without the AFT at the three momenta above within
4%. Samples that pass through the AFT stay wider: through-going K at 0.9 GeV/c
would need about 1.2 MeV/c, so the term does not cover the AFT.

`DstMissingMassGeant4` keeps the `AnaReactionBBFlowBudget` output contract:
the branch-limited `bbflow` tree, component histograms, fit/cutflow CSV, and
the reconstructed-vertex plus mean Bethe--Bloch correction flow. Its primary
K18 momentum is D2U/TM `p_3rd`; native K18 RK remains diagnostic.

The DST rejects canonical path collisions, missing required branches, entry
count mismatches, and returns status 2 for event-number mismatches. Also inspect
underflow and overflow before quoting a core resolution.
