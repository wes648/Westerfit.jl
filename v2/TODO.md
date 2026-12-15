## Minimum v2
# DEV TO DO LIST: 10 Dec 2026
- [?] TT/TPsi length bug runs: runs fine but i didn't touch it?
- [x] 3 stage equiv bug
- [ ] document all operators & bindings
- [ ] Tor Helper<br>
  - [x] Identify which sigma IDs map to which torsional symmetries<br>
  - [ ] Show contributions from each top to arb vt states?<br>
  - [ ] Solve each 1 top ham?<br>
- [x] implement parameter kicker
- [ ] Blends treatment<br>
  - [x] sort line list<br>
  - [x] find not unique lines<br>
  - [ ] calculate intensities for said lines<br>
  - [x] temp replace freqs with int weighted averages<br>
  - [ ] update weights each step
- [x] Journal formatter
- [ ] rebuild old assigners
  - [x] ram36
  - [ ] Expect-Expect-Overlap
- [x] temp line rejector

# TEST TO DO LIST
- [ ] bigger methyl acetate data set
- [ ] ntop+spin case

## Desired for v2
# Later Dev
- [ ] add residual plotter
  - [ ] other uwm style graphs?
- [ ] Explicit Equivalent Rotors<br>
    - Will save lots of computational time
- [ ] Fix dogleg
  - [ ] merge with LBMQ?
- [ ] rebuild old assigners
  - [ ] expect
  - [ ] expect + k
- [ ] try ASD again
- [ ] clean up derivative calculator (10-15% gc time)
- [ ] clean up Hamiltonian (5% gc time)
- [ ] Explore julia app builders
- [ ] temp parameter freezer
- [ ] Fix geodesic accelerator

# Later Tests
- [ ] 3 top molecule
- [ ] equiv top

## LONG TERM TODO / ROADMAP
- [x] v1: 1spin + 1top + rot (Cs)
- [ ] v2: 1spin + ntop + rot (C1)
- [ ] v3: rust conversion, f128 support
- [ ] v4: vibrations
- [ ] v5: multispin
