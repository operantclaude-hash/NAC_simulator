# NAC Development Conversation Summary

This document captures the context and decisions from the development conversation to enable continuation.

## Project Goal

Design an optogenetic Nucleic Acid Compiler (NAC) that can synthesize arbitrary single-stranded DNA sequences using light-controlled nucleotide incorporation.

## Core Mechanism: Coincidence Detection

DNA synthesis requires BOTH:
1. TdT enzyme activation (adds nucleotides to 3'-OH of primer)
2. Single nucleotide release from one binder

This ensures only ONE nucleotide type can be incorporated at a time.

## Scenario Evaluation History

### Initial Approach
Started with generic optogenetic proteins, then systematically evaluated real protein options.

### Scenario A: BICYCL System
- Attempted to use BICYCL-Red (G) and BICYCL-Green (C)
- **Discovery**: These proteins share wavelengths with OPPOSITE effects
  - 525nm: ON for G, OFF for C
  - 660nm: ON for C, OFF for G
- **Problem**: Cannot have G and C both ON or both OFF simultaneously
- **Verdict**: REJECTED - violates orthogonality requirement

### Scenario B: PCB Supplementation
- Uses CcaS (cyanobacteriochrome) for G-binder and PhyB for C-binder
- Both require phycocyanobilin (PCB) chromophore
- **Reference**: Kyung et al. 2017 PNAS demonstrated PCB biosynthesis in mammalian cells
- **Verdict**: RECOMMENDED - only viable option for full orthogonality

### Scenario C: CarH System
- CarH uses adenosylcobalamin (Vitamin B12) - mammalian intrinsic
- **Discovery**: CarH has inverted logic (ON in dark, OFF with green light)
- **Problem**: Broad green sensitivity (500-600nm, sigma ~40nm) overlaps with Dronpa (500nm)
- When activating A at 500nm, get ~60% G activation
- **Verdict**: REJECTED - crosstalk too high

## Key Technical Corrections Made

### LOV2 Does NOT Have 405nm OFF
- **Error**: Initially listed LOV2 as 450nm ON / 405nm OFF
- **Correction**: LOV2 uses DARK REVERSION (~80s thermal relaxation), not active photoswitching
- Updated all figures and simulators to show "dark" instead of "405nm" for LOV2 OFF

### 30nm Rule for Suppression
- Don't use suppressor wavelengths within 30nm of target's OFF wavelength
- Example: T-binder OFF is 650nm, so removed 672nm from T's suppressors (22nm apart)

### Correct Suppressor Configurations
From nac_scenario_B_pcb.html:
```javascript
const configs = {
  A: { on: [450, 500], suppressors: [672, 650, 730] },
  G: { on: [450, 535], suppressors: [650, 730] },
  C: { on: [450, 660], suppressors: [672, 650] },
  T: { on: [450, 750], suppressors: [672, 730] },  // 672 NOT 650 (too close)
};
```

## Figure Development (nac_light_activation_compact.svg)

### Iterative Refinements
1. Started at 720x380px with full chromophore details
2. Removed chromophore column (user has that elsewhere)
3. Compressed to 520x280px
4. Added OFF wavelengths between steps
5. Shrunk steps to match table width (220x180px final)
6. Added 30nm rule filtering to suppressors
7. Made OFF text horizontal (was angled)
8. Removed colors from nucleotide labels (inconsistent styling)
9. Changed LOV2 OFF from "405nm" to "dark"

### Current Figure State
- 220x180px compact format
- Shows: Component table with ON/OFF wavelengths
- Shows: 4 synthesis steps (A → OFF → C → OFF → T → OFF → G → OFF)
- Each step shows: ON wavelengths + SUPPRESS wavelengths
- Each OFF column shows: nucleotide-specific OFF wavelength only (no 405nm for TdT)
- All nucleotide text in #222 (dark gray, no colors)
- LOV2 shows "dark" for OFF, not "405nm"

## Terminology Clarification

- **Optogenetic proteins/photoreceptors**: LOV2, Dronpa, CcaS, PhyB, BphP1 (the protein switches)
- **Chromophores**: The small molecules that absorb light WITHIN those proteins
  - Flavin (FMN) in LOV2
  - HBI in Dronpa
  - PCB in CcaS and PhyB
  - Biliverdin in BphP1

Correct usage: "broad absorption spectra of photoreceptor proteins" NOT "chromophores" when referring to the switches.

## Crosstalk Model

Gaussian bleed with sigma=15nm:
```javascript
const gaussianBleed = (distance) => {
  return Math.exp(-(distance * distance) / (2 * 15 * 15));
};
```

CarH uses broader sigma (~40nm) due to its broad green absorption.

## Open Questions / Future Work

1. Experimental validation of crosstalk predictions
2. Optimal pulse durations for each protein
3. PCB biosynthesis efficiency in target cells
4. Nanobody design for nucleotide specificity
5. TdT engineering for improved optogenetic control

## Files Created

| File | Purpose |
|------|---------|
| nac_simulator.html | Main interactive simulator with architecture visualization |
| nac_scenario_A_bicycl.html | BICYCL scenario (rejected) |
| nac_scenario_B_pcb.html | PCB scenario (recommended) |
| nac_scenario_C_carh.html | CarH dark-active (rejected) |
| nac_scenario_C_carh_v2.html | CarH green-active (rejected) |
| nac_light_activation_compact.svg | Compact figure for abstracts |
| nac_light_activation_figure.svg | Full figure |
| nac_optimization.py | Wavelength optimization |
| nac_protein_alternatives.py | Protein database |

## Session Date

Last updated: January 2025
