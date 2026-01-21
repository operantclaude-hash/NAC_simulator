# NAC Simulator - Optogenetic Nucleic Acid Compiler

Interactive simulators and analysis tools for designing an optogenetic DNA synthesis system using coincidence detection.

## Overview

The Nucleic Acid Compiler (NAC) is a proposed optogenetic system for controlled single-stranded DNA synthesis. It uses light-controlled protein switches to achieve nucleotide-specific incorporation through a coincidence detection mechanism:

1. **optoTdT** - Light-activated Terminal deoxynucleotidyl Transferase (adds nucleotides to 3'-OH)
2. **Nucleotide Binders** - Four optogenetic switches that each release a specific nucleotide (A, T, G, C)

DNA synthesis occurs ONLY when:
- TdT is activated (450nm blue light)
- Exactly ONE nucleotide binder is activated (releasing that nucleotide)
- All other binders are suppressed

## Scenario Comparison

We evaluated three chromophore configurations:

### Scenario A: BICYCL System (REJECTED)
- **Chromophore**: Biliverdin (mammalian intrinsic)
- **Problem**: G and C binders are ANTI-CORRELATED (share 525nm/660nm wavelengths with opposite effects)
- **Verdict**: Cannot achieve full orthogonality - fails <1% crosstalk requirement

### Scenario B: PCB Supplementation (RECOMMENDED)
- **Chromophore**: Phycocyanobilin (PCB) for CcaS and PhyB
- **Proteins**:
  - TdT: LOV2 (450nm ON, dark reversion)
  - A: Dronpa (500nm ON, 405nm OFF)
  - G: CcaS (535nm ON, 672nm OFF) - requires PCB
  - C: PhyB (660nm ON, 730nm OFF) - requires PCB
  - T: BphP1 (750nm ON, 650nm OFF)
- **Pros**: Full 5-switch orthogonality, well-characterized proteins
- **Cons**: Requires PCB biosynthesis genes (PcyA, HO1, Fd, Fnr) or exogenous PCB
- **Reference**: Kyung et al. (2017) PNAS - PCB synthesis demonstrated in mammalian cells

### Scenario C: CarH System (REJECTED)
- **Chromophore**: Adenosylcobalamin/Vitamin B12 (mammalian intrinsic)
- **Problem**: CarH has BROAD green sensitivity (500-600nm) - overlaps with Dronpa (A-binder at 500nm)
- **Verdict**: ~60% crosstalk when adding A - fails <1% crosstalk requirement

## Wavelength Configuration (Scenario B - PCB)

| Component | Protein | ON (nm) | OFF (nm) | Chromophore |
|-----------|---------|---------|----------|-------------|
| optoTdT | LOV2 | 450 | dark | Flavin (intrinsic) |
| A-binder | Dronpa | 500 | 405 | GFP (intrinsic) |
| G-binder | CcaS | 535 | 672 | PCB (supplemented) |
| C-binder | PhyB | 660 | 730 | PCB (supplemented) |
| T-binder | BphP1 | 750 | 650 | Biliverdin (intrinsic) |

**Note**: LOV2 uses dark reversion (~80s) rather than active photoswitching - there is no 405nm OFF for TdT.

## Suppression Strategy

When adding each nucleotide, we must suppress the other binders:

| Adding | ON Wavelengths | SUPPRESS Wavelengths |
|--------|---------------|---------------------|
| A | 450, 500 | 672, 650, 730 |
| G | 450, 535 | 650, 730 |
| C | 450, 660 | 672, 650 |
| T | 450, 750 | 730 (672 too close to T's OFF at 650nm) |

**30nm Rule**: Don't use suppressor wavelengths within 30nm of the target's OFF wavelength to avoid self-suppression.

## File Structure

```
NAC_simulator/
├── simulators/
│   ├── nac_simulator.html          # Main interactive simulator
│   ├── nac_simulator.jsx           # React component source
│   ├── nac_scenario_A_bicycl.html  # BICYCL system (rejected)
│   ├── nac_scenario_B_pcb.html     # PCB system (recommended)
│   ├── nac_scenario_C_carh.html    # CarH dark-active (rejected)
│   └── nac_scenario_C_carh_v2.html # CarH green-active (rejected)
├── figures/
│   ├── nac_light_activation_compact.svg  # Compact figure for abstracts
│   ├── nac_light_activation_figure.svg   # Full-size figure
│   └── nac_light_activation_figure.html  # HTML version
├── analysis/
│   ├── nac_optimization.py         # Wavelength optimization scripts
│   └── nac_protein_alternatives.py # Protein database and analysis
├── docs/
│   └── conversation_summary.md     # Development conversation context
└── README.md
```

## Usage

Open any `.html` file in a browser to run the interactive simulators. They use React loaded from CDN and require no build step.

### Main Simulator Features:
- Toggle individual wavelengths to see component states
- One-click "Add A/T/G/C" buttons with automatic suppression
- Coincidence detection status indicator
- Animated GCAT sequence demonstration
- Visual architecture diagram

## Key Design Decisions

1. **Why PCB?** - Only chromophore system that provides 5 fully orthogonal switches with sufficient spectral separation

2. **Why not BICYCL?** - G and C share wavelengths (525nm activates G but deactivates C; 660nm activates C but deactivates G)

3. **Why not CarH?** - Broad green absorption spectrum (500-600nm) causes ~60% crosstalk with Dronpa at 500nm

4. **LOV2 dark reversion** - LOV2 does NOT have active photoswitching with 405nm; it relies on thermal dark reversion (~80s)

## Crosstalk Model

The simulators use a Gaussian bleed model with sigma=15nm to estimate crosstalk between wavelengths:

```javascript
const gaussianBleed = (distance) => {
  return Math.exp(-(distance * distance) / (2 * 15 * 15));
};
```

At 30nm separation: ~13% crosstalk
At 50nm separation: ~0.4% crosstalk
At 100nm separation: <0.001% crosstalk

## Future Work

1. Experimental validation of predicted crosstalk values
2. Optimization of pulse durations and intensities
3. Testing PCB biosynthesis in target cell lines
4. Nanobody engineering for nucleotide binding specificity

## References

- Kyung et al. (2017) "Efficient synthesis of phycocyanobilin in mammalian cells for optogenetic control of cell signaling" PNAS
- Hirose et al. (2008) "Cyanobacteriochrome CcaS" - CcaS characterization
- Various LOV2, Dronpa, PhyB, BphP1 literature

## License

Research use only.
