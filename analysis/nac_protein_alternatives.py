"""
NAC Optogenetic Switch - Alternative Protein Search
====================================================

Based on literature search, here are known optogenetic proteins with their wavelength pairs.
We need 5 switches: 1 for TdT and 4 for nucleotide binders (A, G, C, T).

Key constraints:
1. Each switch needs distinct ON/OFF wavelength pair
2. TdT ON wavelength must not equal any binder ON wavelength
3. Binder ON wavelengths should be well-spaced (minimize crosstalk)
4. Can invert any switch (swap ON/OFF)
5. OFF wavelengths of non-target binders can be used as suppressors

Sources:
- https://pmc.ncbi.nlm.nih.gov/articles/PMC10484296/
- https://www.optobase.org/
- https://www.nature.com/articles/nmeth.3864
- https://pmc.ncbi.nlm.nih.gov/articles/PMC3771498/
"""

import numpy as np
from itertools import product, combinations, permutations
from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional

SIGMA = 15.0  # Spectral bleed standard deviation

def gaussian_bleed(distance_nm: float, sigma: float = SIGMA) -> float:
    return np.exp(-distance_nm**2 / (2 * sigma**2))

@dataclass
class OptogeneticProtein:
    name: str
    family: str
    on_wl: int   # Activation wavelength
    off_wl: int  # Deactivation wavelength (or "dark" represented as -1)
    reversible: bool
    notes: str = ""

# Comprehensive list of optogenetic proteins with wavelength pairs
# Note: "dark" deactivation is represented as spontaneous thermal reversion
PROTEIN_DATABASE = [
    # Blue light LOV-based (reversible via dark reversion, but can be pulsed)
    OptogeneticProtein("AsLOV2", "LOV", 450, 0, False, "Dark reversion ~80s. Standard blue switch."),
    OptogeneticProtein("iLID", "LOV", 470, 0, False, "Dark reversion. High dynamic range."),
    OptogeneticProtein("VVD/Magnets", "LOV", 450, 0, False, "Dark reversion ~2h. Small, homodimerizes."),
    OptogeneticProtein("EL222", "LOV", 450, 0, False, "Dark reversion ~30s. DNA-binding."),
    OptogeneticProtein("LOVTRAP", "LOV", 450, 0, False, "Light-OFF system (dissociates on blue)."),

    # Photoswitchable fluorescent proteins (truly reversible with two wavelengths)
    OptogeneticProtein("Dronpa", "FP", 400, 500, True, "ON at 400nm, OFF at 500nm. Green FP."),
    OptogeneticProtein("Padron", "FP", 500, 400, True, "ON at 500nm, OFF at 400nm. Opposite of Dronpa."),
    OptogeneticProtein("rsCherry", "FP", 550, 450, True, "Red reversible. ON ~550, OFF ~450."),
    OptogeneticProtein("Dreiklang", "FP", 365, 405, True, "ON at 365nm, OFF at 405nm. Switches at UV."),

    # Phytochromes (red/far-red reversible)
    OptogeneticProtein("PhyB-PIF", "Phytochrome", 660, 730, True, "Plant phytochrome. Needs PCB cofactor."),
    OptogeneticProtein("PhyA-FHY1", "Phytochrome", 660, 730, True, "Similar to PhyB. Smaller PIF domain."),
    OptogeneticProtein("Cph1", "Phytochrome", 660, 730, True, "Cyanobacterial. Needs PCB."),
    OptogeneticProtein("DrBphP", "BphP", 660, 780, True, "D. radiodurans. Dimer at 780, monomer at 660."),

    # Bacterial phytochromes (NIR, uses biliverdin - endogenous in mammals)
    OptogeneticProtein("BphP1-PpsR2", "BphP", 740, 650, True, "NIR. ON at 740-780, OFF at 636-680."),
    OptogeneticProtein("BphP1-QPAS1", "BphP", 760, 680, True, "Improved version. Faster kinetics."),

    # Cyanobacteriochromes (broad spectral range)
    OptogeneticProtein("CcaS-CcaR", "CBCR", 535, 670, True, "Green/red switch."),
    OptogeneticProtein("AM1_1557g2", "CBCR", 650, 540, True, "Red/green CBCR."),
    OptogeneticProtein("AM1_C0023g2-PCB", "CBCR", 650, 539, True, "Red-absorbing Pr / green-absorbing Pg."),
    OptogeneticProtein("AM1_C0023g2-BV", "CBCR", 699, 618, True, "Far-red Pfr / orange Po. Uses biliverdin."),

    # Cryptochromes
    OptogeneticProtein("CRY2-CIB1", "Cryptochrome", 450, 0, False, "Blue. Dark reversion. Tends to cluster."),

    # UVR8
    OptogeneticProtein("UVR8-COP1", "UVR8", 290, 0, False, "UV-B. Slow dark reversion."),

    # Cobalamin-binding (green-light OFF)
    OptogeneticProtein("CarH-CBD", "CBD", 0, 530, True, "Dark=ON, Green=OFF. Oligomer in dark."),
]

# Current NAC configuration
CURRENT_CONFIG = {
    'TdT': OptogeneticProtein("LOV2", "LOV", 450, 405, True, "Current TdT switch"),
    'A': OptogeneticProtein("Dronpa", "FP", 500, 405, True, "A-binder"),
    'G': OptogeneticProtein("BICYCLE-Red", "CBCR", 580, 520, True, "G-binder. Custom engineering."),
    'C': OptogeneticProtein("PhyB", "Phytochrome", 660, 730, True, "C-binder"),
    'T': OptogeneticProtein("BphP1", "BphP", 750, 650, True, "T-binder"),
}

def get_truly_reversible_proteins() -> List[OptogeneticProtein]:
    """Get only proteins with two distinct activation wavelengths (truly photoswitchable)."""
    return [p for p in PROTEIN_DATABASE if p.reversible and p.on_wl > 0 and p.off_wl > 0]

def evaluate_protein_set(
    tdt: Tuple[str, int, int],  # (name, on, off)
    binders: List[Tuple[str, int, int]],  # [(name, on, off), ...] for A, G, C, T
    sigma: float = SIGMA
) -> Dict:
    """
    Evaluate a set of proteins for NAC application.

    Returns crosstalk score and analysis.
    """
    tdt_name, tdt_on, tdt_off = tdt

    # Check validity: TdT ON must not equal any binder ON
    binder_ons = [b[1] for b in binders]
    if tdt_on in binder_ons:
        return {'valid': False, 'reason': 'TdT ON = binder ON'}

    # Check all binder ONs are distinct
    if len(set(binder_ons)) != len(binder_ons):
        return {'valid': False, 'reason': 'Binder ONs not distinct'}

    # Calculate crosstalk for each nucleotide addition scenario
    total_crosstalk = 0.0
    scenarios = {}
    nucleotides = ['A', 'G', 'C', 'T']

    for i, target_nuc in enumerate(nucleotides):
        target = binders[i]
        target_name, target_on, target_off = target

        # Required lights ON
        lights_on = [tdt_on, target_on]

        # Available suppressors: OFF wavelengths of other binders
        suppressors = []
        for j, other_nuc in enumerate(nucleotides):
            if j != i:
                other = binders[j]
                other_off = other[2]
                # Can use if not in lights_on and not = tdt_off
                if other_off not in lights_on and other_off != tdt_off:
                    suppressors.append((other_nuc, other_off))

        all_lights = lights_on + [s[1] for s in suppressors]

        # Calculate crosstalk to each non-target binder
        scenario_crosstalk = 0.0
        crosstalk_details = {}

        for j, other_nuc in enumerate(nucleotides):
            if j != i:
                other = binders[j]
                other_name, other_on, other_off = other

                # Activation from all lights
                activation = sum(gaussian_bleed(abs(l - other_on), sigma) for l in all_lights)
                suppression = sum(gaussian_bleed(abs(l - other_off), sigma) for l in all_lights)

                net = activation - suppression
                crosstalk_details[other_nuc] = {
                    'on': other_on, 'off': other_off,
                    'activation': activation, 'suppression': suppression, 'net': net
                }

                if net > 0:
                    scenario_crosstalk += net

        scenarios[target_nuc] = {
            'lights_on': lights_on,
            'suppressors': suppressors,
            'crosstalk_details': crosstalk_details,
            'total': scenario_crosstalk
        }
        total_crosstalk += scenario_crosstalk

    # Calculate minimum binder ON spacing
    min_spacing = min(abs(binder_ons[i] - binder_ons[j])
                      for i in range(len(binder_ons))
                      for j in range(i+1, len(binder_ons)))

    return {
        'valid': True,
        'total_crosstalk': total_crosstalk,
        'min_binder_spacing': min_spacing,
        'scenarios': scenarios,
        'config': {
            'TdT': tdt,
            'A': binders[0],
            'G': binders[1],
            'C': binders[2],
            'T': binders[3],
        }
    }

def search_alternative_proteins():
    """
    Search for better protein combinations from the database.
    """
    reversible = get_truly_reversible_proteins()

    print("=" * 70)
    print("AVAILABLE TRULY REVERSIBLE OPTOGENETIC PROTEINS")
    print("=" * 70)
    print(f"{'Name':<20} {'Family':<12} {'ON':<6} {'OFF':<6} Notes")
    print("-" * 70)
    for p in reversible:
        print(f"{p.name:<20} {p.family:<12} {p.on_wl:<6} {p.off_wl:<6} {p.notes[:30]}")

    print("\n" + "=" * 70)
    print("CURRENT NAC CONFIGURATION")
    print("=" * 70)

    current_tdt = ('LOV2', 450, 405)
    current_binders = [
        ('Dronpa', 500, 405),      # A
        ('BICYCLE-Red', 580, 520), # G
        ('PhyB', 660, 730),        # C
        ('BphP1', 750, 650),       # T
    ]

    result = evaluate_protein_set(current_tdt, current_binders)
    print(f"\nTotal crosstalk: {result['total_crosstalk']:.4f}")
    print(f"Min binder spacing: {result['min_binder_spacing']}nm")

    print("\nWavelength layout:")
    all_wls = [(450, 'TdT-ON'), (405, 'TdT-OFF')]
    for nuc, binder in zip(['A', 'G', 'C', 'T'], current_binders):
        all_wls.append((binder[1], f'{nuc}-ON'))
        all_wls.append((binder[2], f'{nuc}-OFF'))
    for wl, label in sorted(all_wls):
        print(f"  {wl}nm: {label}")

    # Now search for alternatives
    print("\n" + "=" * 70)
    print("SEARCHING FOR BETTER TdT ALTERNATIVES")
    print("=" * 70)
    print("(Keeping binders fixed, finding TdT proteins that don't share 405nm)")

    # The problem: TdT and A both use 405nm (as OFF), which is fine
    # But TdT-ON (450) is close to A-ON (500), causing crosstalk
    # What if we use a different TdT switch?

    tdt_alternatives = [
        ('AsLOV2-standard', 450, 405),      # Current
        ('EL222', 450, 0),                   # Dark reversion (no active OFF)
        ('PhyB-like', 660, 730),             # Red/far-red - but conflicts with C!
        ('BphP1-like', 740, 650),            # NIR - conflicts with T's OFF
        ('CcaS-like', 535, 670),             # Green/red
        ('Custom-UV-LOV', 405, 365),         # Hypothetical UV-shifted LOV
    ]

    print("\nTesting TdT alternatives with current binders:")
    print(f"{'TdT Switch':<20} {'ON':<6} {'OFF':<6} {'Crosstalk':<12} {'Valid':<8} Notes")
    print("-" * 70)

    for alt in tdt_alternatives:
        name, on, off = alt
        result = evaluate_protein_set(alt, current_binders)
        if result['valid']:
            print(f"{name:<20} {on:<6} {off:<6} {result['total_crosstalk']:<12.4f} {'Yes':<8}")
        else:
            print(f"{name:<20} {on:<6} {off:<6} {'N/A':<12} {'No':<8} {result['reason']}")

    # Key insight: The problem is the A-binder (Dronpa) using 405nm OFF
    # which is same as TdT OFF, preventing us from using it as suppressor
    print("\n" + "=" * 70)
    print("THE CORE PROBLEM")
    print("=" * 70)
    print("""
The crosstalk issue (0.8077) occurs when adding C or T because:
1. We turn on TdT (450nm) + C/T binder
2. 450nm bleeds slightly toward A-ON (500nm)
3. We CANNOT use 405nm (A-OFF) as suppressor because it would turn off TdT too!

SOLUTION OPTIONS:
1. Find a different A-binder protein that doesn't use 405nm as OFF
2. Find a different TdT protein that doesn't use 405nm as OFF
3. Accept the crosstalk and compensate computationally

Let's search for A-binder alternatives:
""")

    print("\n" + "=" * 70)
    print("SEARCHING FOR A-BINDER ALTERNATIVES")
    print("=" * 70)

    # A-binder alternatives that don't use 405nm
    a_alternatives = [
        ('Dronpa', 500, 405),           # Current - shares 405 with TdT
        ('Padron', 500, 400),           # Similar but 400 vs 405
        ('rsCherry', 550, 450),         # Red-shifted but conflicts with TdT-ON!
        ('CcaS-like', 535, 670),        # Green/red - 670 OFF is far from TdT
        ('Custom-Green', 520, 580),     # Hypothetical green switch
    ]

    print(f"\n{'A-binder':<15} {'ON':<6} {'OFF':<6} {'Crosstalk':<12} {'Spacing':<10} Notes")
    print("-" * 70)

    for alt in a_alternatives:
        name, on, off = alt
        test_binders = [
            alt,                          # A
            ('BICYCLE-Red', 580, 520),    # G
            ('PhyB', 660, 730),           # C
            ('BphP1', 750, 650),          # T
        ]
        result = evaluate_protein_set(current_tdt, test_binders)
        if result['valid']:
            notes = "BETTER!" if result['total_crosstalk'] < 0.8 else ""
            if off == 405:
                notes = "Same problem (405)"
            print(f"{name:<15} {on:<6} {off:<6} {result['total_crosstalk']:<12.4f} {result['min_binder_spacing']:<10}nm {notes}")
        else:
            print(f"{name:<15} {on:<6} {off:<6} {'N/A':<12} {'N/A':<10} {result['reason']}")

    # The real solution: use an A-binder with OFF wavelength not at 405
    print("\n" + "=" * 70)
    print("OPTIMAL THEORETICAL CONFIGURATION")
    print("=" * 70)
    print("""
If we could find/engineer an A-binder with OFF wavelength NOT at 405nm,
we could use it as a suppressor when adding C or T.

IDEAL A-binder properties:
- ON around 500-530nm (green, well-spaced from TdT at 450)
- OFF around 580-620nm (orange/red, doesn't conflict with TdT-OFF)

Candidate: A CBCR-based green switch like a modified CcaS
- ON: 535nm (green)
- OFF: 670nm (red)

Let's test this hypothetical configuration:
""")

    hypothetical_a = ('CBCR-Green', 535, 620)  # Hypothetical green CBCR
    test_binders = [
        hypothetical_a,               # A: 535 ON, 620 OFF
        ('BICYCLE-Red', 580, 520),    # G: 580 ON, 520 OFF
        ('PhyB', 660, 730),           # C: 660 ON, 730 OFF
        ('BphP1', 750, 650),          # T: 750 ON, 650 OFF
    ]

    result = evaluate_protein_set(current_tdt, test_binders)

    print(f"Hypothetical config with CBCR-Green A-binder:")
    print(f"  Total crosstalk: {result['total_crosstalk']:.4f}")
    print(f"  Min binder spacing: {result['min_binder_spacing']}nm")

    if result['valid']:
        print("\nScenario breakdown:")
        for nuc, scenario in result['scenarios'].items():
            print(f"\n  Adding {nuc}:")
            print(f"    Lights ON: {scenario['lights_on']}")
            print(f"    Suppressors: {scenario['suppressors']}")
            print(f"    Scenario crosstalk: {scenario['total']:.4f}")

    return result

if __name__ == "__main__":
    search_alternative_proteins()
