# FAnSSIE ocean–ice-sheet coupling branch

`fanssie-ocn-glc-coupling` on E3SM-Ocean-Discussion/E3SM is a long-lived, shared development branch for coupling MPAS-Ocean and MALI in E3SM, as part of FAnSSIE, the Framework for Antarctic System Science in E3SM. Polaris pins it as the submodule `e3sm_submodules/FAnSSIE` for its ocean–ice-sheet tasks, which are regression-tested with Polaris's `fanssie_pr` suite. Everything else in Polaris builds from E3SM-Project.

## Rules

- The branch only gains commits. Never force-push or rebase it.
- Work starts from this branch and merges back in through pull requests to it, so that each pull request shows only its own changes. Pull requests are merged with a merge commit. Upstream pull requests the work depends on are merged in as they are. Small fixes, and changes to this file, may be committed directly.
- E3SM master is merged in from time to time.
- Every change except to this file gets a row in the ledger below, so that nothing is lost. The row is added by a direct commit right after the pull request merges, not in the pull request, so that a pull request holds only code. The row gives the merge commit and names any other change on this branch that the change needs. The Upstream column links the pull request that carries the change upstream, whose state is on GitHub; the row notes only how this branch's copy differs from it.
- Moving changes into E3SM is encouraged but not required. To move one, cherry-pick its pull request's commits (`git log <merge>^1..<merge>^2`) onto E3SM master. Bring any changes made in upstream review back to this branch before master is next merged in.
- Test each change to the code with Polaris's `fanssie_pr` suite against a baseline from the previous commit of this branch.

## Ledger

Base: E3SM master `6816738295` (2026-10-15).

| Change | Source | Upstream |
|---|---|---|
| New land-ice melt equations and options | cbegeman:ocn/modify-land-ice-melt-equations | E3SM#8047 |
| Fixes for E3SM#8047 | xylar:ocn/modify-land-ice-melt-equations-fixes | suggested for cherry-picking on E3SM#8047; not in it yet |
| Two-way land-ice coupling in driver-moab | E3SM-Project:rljacob/mbcpl/port-mali | E3SM#8661 |
| Ice-shelf melt coupling between MPAS-Ocean and MALI, including the three rows above | xylar:ocn-glc/ice-shelf-melt-coupling | E3SM#8887, rebased onto master on 2026-11-18 (head `1a61d1655e`), with 162, 163, 166, 172, 179, 181, 193, 197 and 201; FAnSSIE has the pre-rebase commits (`456d451074`) |
| Wetting and drying with RK4 and a subglacial thin film | cbegeman:ocn/limit-grounded-land-ice-pressure | E3SM-Ocean-Discussion#119 |
| Copy land-ice pressure only over nCellsAll, a fix for E3SM-Ocean-Discussion#119 | `26fb0b6bed` from xylar:ocn/thin-film-wetting-drying, cherry-picked | suggested on E3SM-Ocean-Discussion#119; not in it yet |
| Zero land-ice fluxes where the ice is grounded | xylar:ocn/fix-land-ice-fluxes-in-grounded-cells | E3SM-Ocean-Discussion#141 |
| Keep the floating mask zero where there is no land ice | xylar:ocn/fix-floating-mask-in-open-ocean | E3SM-Ocean-Discussion#142 |
| Advance the time-varying forcing clock with every time integrator | xylar:ocn/fix-time-varying-forcing-clock (E3SM-Ocean-Discussion#143, merged as `c1df64a79c`) | none yet |
| Make the submesoscale parameterization respect wetting and drying | xylar:ocn/fix-submesoscale-wetting-drying (E3SM-Ocean-Discussion#145, merged as `e41c36ea28`) | none yet |
| Keep the top drag in KPP's friction velocity with implicit drag | xylar:ocn/fix-implicit-top-drag-friction-velocity (E3SM-Ocean-Discussion#146, merged as `e81b3b0223`) | none yet |
| Avoid dividing by zero in the sea-ice salt limit | xylar:ocn/fix-sea-ice-salt-limiter (E3SM-Ocean-Discussion#147, merged as `58b634e761`) | none yet |
| Add an option to limit Jacobian_from_TS to each cell's water column | xylar:ocn/limit-jacobian-pressure-gradient (E3SM-Ocean-Discussion#148, merged as `cf11862786`) | none yet |
| Add an option to evaluate jm at each layer's depth | xylar:ocn/jm-eos-at-actual-depth (E3SM-Ocean-Discussion#149, merged as `a368328ed2`) | none yet |
| Set the melt rate from the heat balance in nearly fresh water | xylar:ocn/fix-fresh-water-melt-rate (E3SM-Ocean-Discussion#150, merged as `9bc9914a4b`) | none yet |
| Merge MALI-Dev's `develop` at `5e80df1145` (2026-10-09) | MALI-Dev:develop via xylar:mali/merge-mali-dev-develop (E3SM-Ocean-Discussion#151, merged as `a026eeb597`) | E3SM#9149 |
| Remove the surface air temperature lapse rate from MALI's namelist | xylar:mali/remove-lapse-rate-from-namelist (E3SM-Ocean-Discussion#156, merged as `d1c104ddb4`) | MALI-Dev/E3SM#213 |
| Let case variables name MALI's input files | xylar:mali/inputs-named-by-case-variables (E3SM-Ocean-Discussion#157, merged as `5cda8a32a0`) | MALI-Dev/E3SM#214 |
| Let the MCT driver run a prognostic ocean without an atmosphere | xylar:cpl/allow-ocean-without-atmosphere (E3SM-Ocean-Discussion#158, merged as `4a0786855c`) | none yet |
| Add wetting and drying and tidal forcing to E3SM's MPAS-Ocean | xylar:ocn/wetting-drying-tidal-forcing-in-e3sm (E3SM-Ocean-Discussion#159, merged as `5431b386d1`) | none yet |
| Keep the input floating fraction with wetting and drying | xylar:ocn/keep-floating-fraction-with-wetting-drying (E3SM-Ocean-Discussion#160, merged as `f1bf51f815`) | none yet |
| Let case variables name MPAS-Ocean's input files | xylar:ocn/inputs-named-by-case-variables (E3SM-Ocean-Discussion#161, merged as `ca14c03594`) | none yet |
| Add an option that keeps glc's runoff out of the ocean | xylar:cpl/glc-runoff-to-ocean-option (E3SM-Ocean-Discussion#162, merged as `07136f62cf`) | E3SM#8887 (`3110f4572f`) |
| Conserve glc-ocean fluxes under ice shelves and without an atmosphere | xylar:cpl/ocean-coupler-areas-from-glc-map (E3SM-Ocean-Discussion#163, merged as `4bb91b23e3`); needs E3SM-Ocean-Discussion#162 | E3SM#8887 (`3e5c914877`, `1399560f1d`) |
| Apply the grounded-ice pressure cap in one threaded loop, a fix for E3SM-Ocean-Discussion#119 | xylar:ocn/thread-safe-land-ice-pressure-cap (E3SM-Ocean-Discussion#164, merged as `771214f3f7`) | suggested for E3SM-Ocean-Discussion#119; not in it yet |
| Convert land-ice pressure to depth with one ocean density, a fix for E3SM-Ocean-Discussion#119 | xylar:ocn/land-ice-pressure-cap-ocean-density (E3SM-Ocean-Discussion#165, merged as `059ee8fa41`); needs E3SM-Ocean-Discussion#164 | suggested for E3SM-Ocean-Discussion#119; not in it yet |
| Update the land-ice mask from the ice fraction during a run | xylar:ocn/land-ice-mask-from-fraction (E3SM-Ocean-Discussion#166, merged as `76001323e6`) | E3SM#8887 (`786a8e42eb`, `0cdbd3c295`) |
| Write the land-ice geometry to monthly means when coupled to glc | xylar:ocn/land-ice-geometry-in-monthly-means (E3SM-Ocean-Discussion#167, merged as `bf0c452408`) | none yet |
| Make MALI's data-mode export follow its thickness file | xylar:mali/update-masks-after-data-mode-read (E3SM-Ocean-Discussion#168, merged as `62ef616442`) | MALI-Dev/E3SM#216 |
| Skip frazil and melt where glc has too little floating ice to receive them | xylar:ocn/skip-frazil-without-glc-floating-ice (E3SM-Ocean-Discussion#169, merged as `3022261e84`) | none yet |
| Treat slivers of imported land ice as open ocean | xylar:ocn/ignore-tiny-glc-ice-fractions (E3SM-Ocean-Discussion#170, merged as `a9d9e2ff64`); needs E3SM-Ocean-Discussion#169 | none yet |
| Take the heat capacity of land ice from E3SM's constants, as MALI does | xylar:ocn/land-ice-heat-capacity-matches-mali (E3SM-Ocean-Discussion#171, merged as `9f52dc417d`) | none yet |
| Book the enthalpy of ice-shelf water in glc's heat budget | xylar:cpl/ice-enthalpy-in-glc-heat-budget (E3SM-Ocean-Discussion#172, merged as `7611b2feca`) | E3SM#8887 (`7cd7a5a847`, `63ff7a6949`) |
| Melt in thin-film cells under glc's floating ice | xylar:ocn/thin-film-melt-under-glc-floating-ice (E3SM-Ocean-Discussion#173, merged as `609a726fb9`) | none yet |
| Let a case variable set MALI's data-mode reference time | xylar:landice/data-mode-reference-time (E3SM-Ocean-Discussion#174, merged as `2bb65b8d15`); needs E3SM-Ocean-Discussion#157 | MALI-Dev/E3SM#219 |
| Split the PV-flux Coriolis form between the split integrators' modes, behind `config_split_pv_coriolis` (default off) | xylar:se-pv-coriolis (E3SM-Ocean-Discussion#176, merged as `50788758b0`) | E3SM-Ocean-Discussion#177 (for discussion, against master) |
| Skip MALI's ocean thermal-forcing fields when their packages are off | xylar:landice/skip-inactive-thermal-forcing-fields (E3SM-Ocean-Discussion#178, merged as `5beb3f4f34`) | MALI-Dev/E3SM#219 (second commit) |
| Let E3SM namelists set `config_split_pv_coriolis` | xylar:se-pv-coriolis (E3SM-Ocean-Discussion#180, merged as `83956f591f`); needs E3SM-Ocean-Discussion#176 | E3SM-Ocean-Discussion#177 (second commit; for discussion, against master) |
| Let a case map glc's ice-shelf geometry to the ocean with its own map, `GLC2OCN_SHELF_SMAPNAME` (MCT driver; default the flux map) | xylar:cpl/smoothed-glc-geometry-map (E3SM-Ocean-Discussion#179, merged as `46549a6b31`) | E3SM#8887 (`33c90dbe1d`) |
| Ramp the land-ice pressure MPAS-Ocean imports from glc over each glc coupling interval, behind `config_glc_ice_shelf_coupling_ramp_land_ice_pressure` (default off) | xylar:ocn-glc/ramp-land-ice-pressure (E3SM-Ocean-Discussion#181, merged as `9d52375cfa`) | E3SM#8887 (`a199457173`) |
| Rebuild MALI's FEM grid only when its masks change; `config_always_compute_fem_grid` now defaults to `.false.` | xylar:mali/fix-fem-grid-rebuild-check-fanssie, the commits of MALI-Dev/E3SM#211 cherry-picked (E3SM-Ocean-Discussion#182, merged as `8ad4a25be0`) | MALI-Dev/E3SM#211 |
| Merge MALI-Dev's `develop` at `10664726d3` (2026-11-07) | MALI-Dev:develop via xylar:mali/merge-mali-dev-develop-2026-11-07 (E3SM-Ocean-Discussion#183, merged as `7f3288a4a9`) | E3SM#9149 |
| Add `normalLayerThicknessFlux`, the thickness flux the integrator applies, for exact mean transports, behind `config_compute_normal_layer_thickness_flux` (default off) | xylar:ocn/add-normal-layer-thickness-flux (E3SM-Ocean-Discussion#184, merged as `c77fad6d3b`) | none yet |
| Use the edge-mean thickness in momentum vertical advection, which upwind flux thicknesses at film edges had made run away | xylar:ocn/vadv-edge-mean-thickness (E3SM-Ocean-Discussion#185, merged as `3cafa3f0d7`) | none yet |
| Initialize CVMix's boundary-layer index without KPP, so convection applies over the whole column and runs repeat | xylar:ocn/fix-uninitialized-cvmix-obl-index-fanssie (E3SM-Ocean-Discussion#186, merged as `8341aa1592`) | E3SM-Project/E3SM#8984 |
| Limit split-explicit tracer advection against the state it updates, not the time-centered one, which let salinity overshoot its bounds | xylar:ocn/fix-split-explicit-tracer-fct-base-state (E3SM-Ocean-Discussion#187, merged as `c0bb6902ab`) | none yet (branch is on E3SM master's history) |
| Update the Physical Constants Dictionary to 0.3.0, which Polaris main requires | E3SM master's `1f86b72890` and `e15d4e6995` cherry-picked, via xylar:ocn/update-pcd-to-0.3.0-fanssie (E3SM-Ocean-Discussion#188, merged as `256d1c6d19`) | already on E3SM master |
| Add an option (`config_thin_film_cap_inflow_thickness`, off by default) to cap the flux thickness of inflow into thin wetting-and-drying columns, whose upwind value drove jets through films opening at the grounding line | xylar:ocn/cap-thin-film-inflow-flux-thickness (E3SM-Ocean-Discussion#189, merged as `541e83b42d`) | none yet (branch is on E3SM master's history) |
| Renormalize the vertical distribution of surface fluxes (and of subglacial runoff) over each column, instead of putting what would pass below the sea floor into the bottom layer, which in thin columns under ice shelves made frazil and concentrated salt | xylar:ocn/renormalize-surface-flux-absorption (E3SM-Ocean-Discussion#190, merged as `7b66c46036`) | none yet (branch is on E3SM master's history) |
| Add the case variable `GLC2OCN_SHELF_MASK` (`below_sea_level` by default, bit-for-bit); `ungrounded` leaves grounded ice out of MALI's ice-shelf geometry export, to match an ocean initial condition that averages over floating ice only | xylar:cpl/glc2ocn-shelf-mask (E3SM-Ocean-Discussion#193, merged as `82f0e06056`) | E3SM#8887 (`2ea00a926c`) |
| Limit the ocean's ice-shelf melt to the floating ice MALI makes available: with `config_glc_ice_shelf_coupling_cap_melt` (MPAS-Ocean) and `config_ocean_melt_fraction_coupling` (MALI), which must match and are off by default (bit-for-bit), MALI exports each floating cell's ice up to `config_ocean_melt_reference_thickness`, the ocean returns the fraction it melted, and MALI removes that ice in the first time step of its next coupling interval | xylar:ocn/limit-ocean-melt-to-glc-floating-ice (E3SM-Ocean-Discussion#195, merged as `c0f6176e82`) | none yet |
| Keep MPAS-Ocean's land-ice mask from the initial condition for the whole run, undoing 166's update from the imported ice fraction; the coupler's ocean domain and MPAS-Seaice's mask never change, so a moving mask aborted restarts and sent frazil under the ice to sea ice | xylar:ocn/keep-land-ice-mask-fixed-fanssie (E3SM-Ocean-Discussion#197, merged as `f72bfe9f49`) | E3SM#8887 (`eec3225332`) |
| Limit the GM bolus velocity with wetting and drying, as 145 does the submesoscale velocity, where it is added to the transport velocity; split-explicit callers may pass the baroclinic wetting factor | xylar:ocn/limit-gm-with-wetting-drying (E3SM-Ocean-Discussion#198, merged as `32c47f4c8b`) | none yet |
| Stop MPAS-Ocean at initialization if a planar mesh's `sphere_radius` differs from E3SM's radius, since the ocean converts its coupler areas with it and the other components with E3SM's | xylar:ocn/check-planar-sphere-radius (E3SM-Ocean-Discussion#200, merged as `e2d8b29a56`) | none yet; goes with E3SM#9208, which checks spherical meshes |
| Require a melt formulation that applies glc's conductive heat flux; send glc the ocean's interface enthalpy flux (`Foxo_ismf_h`, replacing `Foxo_ismf_frazil`) so the coupler's ice-shelf heat budget closes; under `CESM1_MOD`, start each land-ice pressure ramp when glc's geometry arrives. With 195's melt cap on, glc's heat budget needs the removed ice, which 199 adds | xylar:ocn/glc-shelf-enthalpy-and-ramp-timing (E3SM-Ocean-Discussion#201, merged as `735934474c`) | E3SM#8887 (`7087217208`, `a43ef9ddfd`, `1a61d1655e`) |
| With 195's melt cap, keep the melt MALI could not remove (ice calved or moved since its export) as a debt per cell and repay it in the same step from floating ice, the cell's own first, then its nearest neighbors' (about 3e-6 of the melt removed); MALI reports the ice it removed and its latent heat, and the cap now scales the melt's enthalpy too, so the coupler's water and heat budgets close with the cap | xylar:ocn/run-glc-before-ocn (E3SM-Ocean-Discussion#199, merged as `6ff057f455`); needs 195 and 201 | none yet |

## Plan for E3SM pull requests

The changes in the ledger reach E3SM master through a few pull requests, each with one conceptual focus, so that they can be reviewed and merged by early 2027. The land-ice melt equations and the ice-shelf melt coupling go first; everything else builds on them. This plan is updated as pull requests open and merge. Numbers without a repository are E3SM-Ocean-Discussion pull requests.

"Production" below means E3SM's default ocean configuration: the `split_explicit_ab2` time integrator, centered flux thickness, no wetting and drying and explicit top drag. Pull requests that change production results need full non-BFB testing. Two pull requests change results only in configurations no production run uses: the `split_explicit` time integrator and prognostic MALI coupled to the ocean. Whether those count as production for testing is still open.

| E3SM pull request | Includes | Production results | Notes |
|---|---|---|---|
| Modify land ice melt equations (E3SM#8047) | the fixes for E3SM#8047, 171, and MPAS-Ocean's ice-shelf melt constants taken from E3SM's shared constants with PCD values (E3SM#9056), including the ice-shelf seawater density for buoyancy (E3SM#9125) | change for cryosphere configurations with active melt; 171 alone leaves data mode unchanged, but constants whose PCD values differ could change it | first; test data mode too |
| Couple ice-shelf melt between MPAS-Ocean and MALI (E3SM#8887) | E3SM#8661 (merged), 162, 163, 166, 172, 179, 181, 193, 197, 201 | unchanged without glc (identical in all shared fields of a WCYCL1850 MCT test, see below); change with glc coupled | after E3SM#8047 |
| Evaluate the jm equation of state at each layer's actual depth (E3SM#9191) | 149 | change in every configuration, most under and near ice shelves | independent |
| Fix ice-shelf melt, boundary-layer and equation-of-state edge cases | 146, 147, 148, 150, 190 | change: 190 changes columns under ice shelves thinner than a few hundred meters; 146 matters only with implicit top drag, 150 only in nearly fresh water | after E3SM#8047; the only pull request besides E3SM#9191 left to change production results; 147 (sea-ice salt limit) could instead be a separate one-line fix |
| Support wetting and drying under land ice with a subglacial thin film | 119 with its fixes (`26fb0b6bed`, 164, 165), 141, 142, 145, 159, 160, 185, 189, 198 | BFB | the largest; 185 and 189 (flux thickness at the thin film's edge) could be split off; test 189 in wetting-and-drying cases without ice shelves |
| Support wetting and drying with the split-explicit time integrator | 175 | not tested (draft); expected unchanged without wetting and drying or tidal forcing | after the thin-film pull request; 175 is a draft until its melt gap against RK4 closes; 194 (draft, stacked on 175) carries 198's split-explicit call sites (`b661a41e13`) and a cherry-pick of 198 |
| Fix the split-explicit time integrator | 187, 176 and 180 (upstream draft 177), possibly 153 | BFB | changes `split_explicit` results |
| Couple MPAS-Ocean and MALI for moving grounding lines | 169, 170, 173, 195, 199 | BFB; results change only with prognostic MALI coupled to the ocean | the rest of this coupling is in E3SM#8887; 173 needs the thin-film pull request |
| Support idealized ice-shelf cases in E3SM | 143, 158, 161, 167, 184 | BFB | independent |
| Use E3SM's shared physical constants in MPAS-Ocean (E3SM#9208) | 200, as a follow-up | 200 alone: BFB; planar meshes whose `sphere_radius` isn't E3SM's radius now stop at initialization | 200 joins E3SM#9208 or follows it once merged |

On 2026-11-17, these pull requests were tested together and found BFB: 119 with `26fb0b6bed`, 141, 142, 143, 145, 153, 158, 159, 160, 161, 164, 165, 166, 167, 169, 170, 173, 176, 179, 180, 181, 184, 185, 187 and 189. They are every pull request in the table after the edge-case fixes except the draft 175, plus 166, 179 and 181, now in E3SM#8887. The base was E3SM master `29355fe305` with E3SM#8047 and 171, E3SM#8887 with 162, 163 and 172, E3SM#9191, and 146, 147, 148, 150 and 190. The tests ran on Chrysalis with Intel, and cprnc compared every component's restarts and history files with the base's:

- a 5-day SORRME3r3 CRYO1950 run with the MOAB driver: identical;
- `ERS_Vmct_Ld3.ne30pg2_r05_IcoswISC30E3r5.WCYCL1850.chrysalis_intel.allactive-nlmaps` with the MCT driver: identical in every shared field. 179 adds the coupler field `x2oacc_Sg_icemask_floating_fluxes`, so baseline comparisons report a field-list difference only. cprnc could not analyze one coupler-restart field, not yet identified.

The same MCT test with E3SM#8887, 162, 163 and 172 against the tree without them was identical in every shared field; E3SM#8887 drops 11 of E3SM#8047's coupler fields and adds 2. 193 merged after these tests; with its default, its own restart tests are BFB.

MALI's changes reach E3SM through MALI-Dev rather than through these pull requests: 151 and 183 (merges of MALI-Dev's `develop`), 156 (MALI-Dev/E3SM#213), 157 (MALI-Dev/E3SM#214), 168 (MALI-Dev/E3SM#216), 174 and 178 (MALI-Dev/E3SM#219) and 182 (MALI-Dev/E3SM#211). E3SM#9149 brings all of them to E3SM master. Already on E3SM master: 186 (E3SM#8984) and 188.
