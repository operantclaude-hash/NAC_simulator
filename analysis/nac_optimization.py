"""
NAC Optogenetic Switch Optimization
===================================

PROBLEM FORMALIZATION
---------------------

Sets:
  S = {TdT, A, G, C, T}           # Set of all switches
  B = {A, G, C, T} ⊂ S            # Nucleotide binders (target switches)

Given Parameters:
  For each switch i ∈ S:
    λ_on^i   = nominal activation wavelength (nm)
    λ_off^i  = nominal deactivation wavelength (nm)

  σ = 15nm                         # Spectral bleed standard deviation

Decision Variables:
  x_i ∈ {0, 1}  for i ∈ S
    x_i = 0: normal orientation (ON=λ_on, OFF=λ_off)
    x_i = 1: inverted orientation (ON=λ_off, OFF=λ_on)

Derived Wavelengths (given decision x):
  ON(i,x)  = λ_off^i if x_i=1 else λ_on^i
  OFF(i,x) = λ_on^i  if x_i=1 else λ_off^i

Spectral Bleed Model:
  bleed(d) = exp(-d² / 2σ²)        # Gaussian falloff with distance d

For each nucleotide addition scenario s ∈ B:
  Required lights ON:
    L_required(s,x) = {ON(TdT,x), ON(s,x)}

  Available suppressor lights (OFF wavelengths of other binders):
    L_suppress(s,x) = {OFF(j,x) : j ∈ B, j≠s, OFF(j,x) ∉ L_required(s,x), OFF(j,x) ≠ OFF(TdT,x)}

  All lights ON in scenario s:
    L(s,x) = L_required(s,x) ∪ L_suppress(s,x)

Crosstalk Calculation:
  For binder j ≠ s, net crosstalk from all active lights:
    activation_j(s,x) = Σ_{λ∈L(s,x)} bleed(|λ - ON(j,x)|)
    suppression_j(s,x) = Σ_{λ∈L(s,x)} bleed(|λ - OFF(j,x)|)
    crosstalk_j(s,x) = max(0, activation_j - suppression_j)

Validity Constraints:
  C1: ON(s,x) ≠ OFF(TdT,x)         # Target ON must not deactivate TdT
  C2: ON(TdT,x) ≠ OFF(s,x)         # TdT ON must not deactivate target
  C3: |{ON(j,x) : j∈B}| = 4        # All binder ON wavelengths must be distinct

Objective Function:
  min_x  Σ_{s∈B} Σ_{j∈B, j≠s} crosstalk_j(s,x)

Secondary Objective (for tie-breaking):
  max_x  min_{i,j∈B, i≠j} |ON(i,x) - ON(j,x)|   # Maximize minimum binder spacing

Solution Space:
  |{0,1}^5| = 32 configurations
  After validity constraints: 16 usable configurations

"""

import numpy as np
from itertools import product
from dataclasses import dataclass
from typing import Dict, List, Tuple
import json

# Bleed parameter (standard deviation in nm)
SIGMA = 15.0

def gaussian_bleed(distance_nm: float, sigma: float = SIGMA) -> float:
    """Model spectral bleed as Gaussian falloff."""
    return np.exp(-distance_nm**2 / (2 * sigma**2))

@dataclass
class Switch:
    name: str
    protein: str
    on_wl: int  # ON wavelength
    off_wl: int  # OFF wavelength
    nucleotide: str | None  # None for TdT

    def inverted(self) -> 'Switch':
        """Return a new switch with ON/OFF swapped."""
        return Switch(
            name=self.name,
            protein=self.protein,
            on_wl=self.off_wl,
            off_wl=self.on_wl,
            nucleotide=self.nucleotide
        )

# Original switch configurations
ORIGINAL_SWITCHES = {
    'TdT': Switch('TdT', 'LOV2', 450, 405, None),
    'A': Switch('A', 'Dronpa', 500, 405, 'A'),
    'G': Switch('G', 'BICYCLE-Red', 580, 520, 'G'),
    'C': Switch('C', 'PhyB', 660, 730, 'C'),
    'T': Switch('T', 'BphP1', 750, 650, 'T'),
}

def get_config(inversion_bits: Tuple[int, ...]) -> Dict[str, Switch]:
    """
    Generate switch configuration from inversion bits.
    inversion_bits: (TdT, A, G, C, T) - 1 means inverted
    """
    names = ['TdT', 'A', 'G', 'C', 'T']
    config = {}
    for name, bit in zip(names, inversion_bits):
        switch = ORIGINAL_SWITCHES[name]
        config[name] = switch.inverted() if bit else switch
    return config

def calculate_scenario_crosstalk(
    config: Dict[str, Switch],
    target_nuc: str,
    use_suppressors: bool = True
) -> Dict:
    """
    Calculate crosstalk for adding a specific nucleotide.

    Returns detailed breakdown of crosstalk to each non-target binder.
    """
    target_switch = config[target_nuc]
    tdt_switch = config['TdT']

    # Lights that MUST be ON
    lights_on = [tdt_switch.on_wl, target_switch.on_wl]

    # Check for fundamental conflict: does turning on target also hit TdT OFF?
    if target_switch.on_wl == tdt_switch.off_wl:
        return {
            'valid': False,
            'reason': f'Target ON ({target_switch.on_wl}) = TdT OFF',
            'crosstalk': float('inf')
        }

    # Check: does TdT ON hit target OFF?
    if tdt_switch.on_wl == target_switch.off_wl:
        return {
            'valid': False,
            'reason': f'TdT ON ({tdt_switch.on_wl}) = Target OFF ({target_switch.off_wl})',
            'crosstalk': float('inf')
        }

    # Available suppressors: OFF wavelengths of non-target binders
    # But only if they don't conflict with our ON wavelengths
    other_binders = [n for n in ['A', 'G', 'C', 'T'] if n != target_nuc]

    available_suppressors = []
    for name in other_binders:
        off_wl = config[name].off_wl
        # Can't use if it matches any light we need ON
        if off_wl not in lights_on and off_wl != tdt_switch.off_wl:
            # Also check it doesn't accidentally turn off TdT
            if off_wl != tdt_switch.off_wl:
                available_suppressors.append((name, off_wl))

    # For optimal suppression, use all available suppressors
    if use_suppressors:
        suppressor_lights = [wl for _, wl in available_suppressors]
    else:
        suppressor_lights = []

    all_lights_on = lights_on + suppressor_lights

    # Calculate net crosstalk to each non-target binder
    crosstalk_details = {}
    total_crosstalk = 0.0

    for name in other_binders:
        binder = config[name]

        # Sum up activation pressure from all lights
        activation = 0.0
        suppression = 0.0

        for light_wl in all_lights_on:
            # Activation: light hitting ON wavelength
            act_dist = abs(light_wl - binder.on_wl)
            activation += gaussian_bleed(act_dist)

            # Suppression: light hitting OFF wavelength
            sup_dist = abs(light_wl - binder.off_wl)
            suppression += gaussian_bleed(sup_dist)

        net = activation - suppression
        crosstalk_details[name] = {
            'activation': activation,
            'suppression': suppression,
            'net': net,
            'on_wl': binder.on_wl,
            'off_wl': binder.off_wl
        }

        # Only count positive crosstalk (unwanted activation)
        if net > 0:
            total_crosstalk += net

    return {
        'valid': True,
        'lights_on': lights_on,
        'suppressors_used': available_suppressors,
        'all_lights': all_lights_on,
        'crosstalk_details': crosstalk_details,
        'total_crosstalk': total_crosstalk
    }

def evaluate_configuration(
    inversion_bits: Tuple[int, ...],
    use_suppressors: bool = True,
    verbose: bool = False
) -> Dict:
    """
    Evaluate a complete configuration across all 4 nucleotide scenarios.
    """
    config = get_config(inversion_bits)

    results = {
        'inversion_bits': inversion_bits,
        'inversions': [name for name, bit in zip(['TdT', 'A', 'G', 'C', 'T'], inversion_bits) if bit],
        'config': {name: {'on': s.on_wl, 'off': s.off_wl} for name, s in config.items()},
        'scenarios': {},
        'total_crosstalk': 0.0,
        'valid': True,
        'invalid_scenarios': []
    }

    for nuc in ['A', 'G', 'C', 'T']:
        scenario = calculate_scenario_crosstalk(config, nuc, use_suppressors)
        results['scenarios'][nuc] = scenario

        if not scenario['valid']:
            results['valid'] = False
            results['invalid_scenarios'].append(nuc)
            results['total_crosstalk'] = float('inf')
        elif results['valid']:
            results['total_crosstalk'] += scenario['total_crosstalk']

    if verbose and results['valid']:
        print(f"\nConfiguration: invert {results['inversions'] or 'none'}")
        print(f"Wavelength layout:")
        all_wls = []
        for name, s in config.items():
            all_wls.append((s.on_wl, f"{name}-ON"))
            all_wls.append((s.off_wl, f"{name}-OFF"))
        for wl, label in sorted(all_wls):
            print(f"  {wl}nm: {label}")
        print(f"Total crosstalk: {results['total_crosstalk']:.4f}")

    return results

def find_optimal_configuration(use_suppressors: bool = True) -> List[Dict]:
    """
    Exhaustive search over all 32 possible inversion combinations.
    """
    all_results = []

    # Generate all 2^5 = 32 combinations
    for bits in product([0, 1], repeat=5):
        result = evaluate_configuration(bits, use_suppressors)
        all_results.append(result)

    # Sort by total crosstalk (valid configs first)
    all_results.sort(key=lambda r: (not r['valid'], r['total_crosstalk']))

    return all_results

def print_detailed_analysis(result: Dict):
    """Print detailed analysis of a configuration."""
    print("=" * 70)
    inversions = result['inversions']
    print(f"CONFIGURATION: Invert {inversions if inversions else 'NONE (original)'}")
    print("=" * 70)

    print("\nSwitch wavelengths:")
    print("-" * 40)
    for name in ['TdT', 'A', 'G', 'C', 'T']:
        cfg = result['config'][name]
        print(f"  {name:3}: ON={cfg['on']}nm, OFF={cfg['off']}nm")

    print("\nWavelength spectrum (sorted):")
    print("-" * 40)
    all_wls = []
    for name, cfg in result['config'].items():
        all_wls.append((cfg['on'], f"{name}-ON"))
        all_wls.append((cfg['off'], f"{name}-OFF"))

    prev_wl = 0
    for wl, label in sorted(all_wls):
        gap = f"(+{wl - prev_wl}nm)" if prev_wl > 0 else ""
        print(f"  {wl:3}nm: {label:8} {gap}")
        prev_wl = wl

    if not result['valid']:
        print(f"\n❌ INVALID: Cannot add nucleotide(s) {result['invalid_scenarios']}")
        for nuc in result['invalid_scenarios']:
            print(f"   {nuc}: {result['scenarios'][nuc]['reason']}")
        return

    print(f"\nScenario Analysis:")
    print("-" * 40)

    for nuc in ['A', 'G', 'C', 'T']:
        scenario = result['scenarios'][nuc]
        print(f"\n  Adding {nuc}:")
        print(f"    Lights ON: {scenario['lights_on']}")
        print(f"    Suppressors: {scenario['suppressors_used']}")
        print(f"    All lights: {sorted(scenario['all_lights'])}")
        print(f"    Crosstalk to other binders:")

        for other, details in scenario['crosstalk_details'].items():
            net = details['net']
            status = "⚠️ " if net > 0.01 else "✓ "
            print(f"      {status}{other} (ON={details['on_wl']}, OFF={details['off_wl']}): "
                  f"act={details['activation']:.3f}, sup={details['suppression']:.3f}, net={net:+.3f}")

        print(f"    Scenario crosstalk: {scenario['total_crosstalk']:.4f}")

    print(f"\n{'=' * 40}")
    print(f"TOTAL CROSSTALK: {result['total_crosstalk']:.4f}")
    print(f"{'=' * 40}")

def calculate_min_on_spacing(result: Dict) -> int:
    """Calculate minimum spacing between any two ON wavelengths."""
    on_wls = [cfg['on'] for cfg in result['config'].values()]
    min_spacing = float('inf')
    for i, w1 in enumerate(on_wls):
        for w2 in on_wls[i+1:]:
            spacing = abs(w1 - w2)
            if spacing < min_spacing:
                min_spacing = spacing
    return min_spacing

def calculate_min_binder_on_spacing(result: Dict) -> int:
    """Calculate minimum spacing between nucleotide binder ON wavelengths (excluding TdT)."""
    on_wls = [cfg['on'] for name, cfg in result['config'].items() if name != 'TdT']
    min_spacing = float('inf')
    for i, w1 in enumerate(on_wls):
        for w2 in on_wls[i+1:]:
            spacing = abs(w1 - w2)
            if spacing < min_spacing:
                min_spacing = spacing
    return min_spacing

def has_wavelength_conflicts(result: Dict) -> bool:
    """
    Check for wavelength conflicts that make the config unusable:
    1. Two binders sharing ON wavelength (can't distinguish them)
    2. TdT ON wavelength = any binder ON wavelength (can't activate TdT without releasing that nucleotide)
    """
    tdt_on = result['config']['TdT']['on']
    binder_on_wls = [cfg['on'] for name, cfg in result['config'].items() if name != 'TdT']

    # Check if any two binders share ON wavelength
    if len(binder_on_wls) != len(set(binder_on_wls)):
        return True

    # Check if TdT ON equals any binder ON (would always release that nucleotide)
    if tdt_on in binder_on_wls:
        return True

    return False

def find_optimal_with_fixed_tdt_a(use_suppressors: bool = True) -> List[Dict]:
    """
    Search only configurations where TdT and A are NOT inverted.
    Only G, C, T can be flipped (2^3 = 8 combinations).
    """
    all_results = []

    # TdT=0, A=0 fixed; iterate over G, C, T
    for g_bit, c_bit, t_bit in product([0, 1], repeat=3):
        bits = (0, 0, g_bit, c_bit, t_bit)  # TdT, A, G, C, T
        result = evaluate_configuration(bits, use_suppressors)
        all_results.append(result)

    all_results.sort(key=lambda r: (not r['valid'], r['total_crosstalk']))
    return all_results

def main():
    print("NAC Optogenetic Switch Optimization")
    print("=" * 70)
    print("\nSearching all 32 inversion combinations...\n")

    results = find_optimal_configuration(use_suppressors=True)

    # Count valid configurations
    valid_results = [r for r in results if r['valid']]
    print(f"Valid configurations: {len(valid_results)}/32")

    # Filter out configs where binders share ON wavelengths (unusable)
    usable_results = [r for r in valid_results if not has_wavelength_conflicts(r)]
    print(f"Usable configurations (no binder ON wavelength overlap): {len(usable_results)}/32")

    # NOW: Search with TdT and A fixed (the practical constraint)
    print("\n" + "=" * 70)
    print("CONSTRAINED SEARCH: TdT and A-binder FIXED (only flip G, C, T)")
    print("=" * 70)

    fixed_results = find_optimal_with_fixed_tdt_a(use_suppressors=True)
    fixed_valid = [r for r in fixed_results if r['valid']]
    fixed_usable = [r for r in fixed_valid if not has_wavelength_conflicts(r)]

    print(f"\nWith TdT/A fixed: {len(fixed_usable)}/8 usable configurations")

    # Sort fixed results by crosstalk, then spacing
    fixed_usable.sort(key=lambda r: (r['total_crosstalk'], -calculate_min_binder_on_spacing(r)))

    print(f"\n{'Rank':<5} {'Flip G,C,T':<15} {'Crosstalk':<12} {'Min Spacing':<12}")
    print("-" * 50)
    for i, r in enumerate(fixed_usable):
        flipped = []
        if r['inversion_bits'][2]: flipped.append('G')
        if r['inversion_bits'][3]: flipped.append('C')
        if r['inversion_bits'][4]: flipped.append('T')
        flip_str = ','.join(flipped) if flipped else 'none'
        spacing = calculate_min_binder_on_spacing(r)
        print(f"{i+1:<5} {flip_str:<15} {r['total_crosstalk']:<12.4f} {spacing:<12}nm")

    # Detailed analysis of best fixed config
    if fixed_usable:
        print("\n" + "=" * 70)
        print("BEST CONFIGURATION (TdT/A fixed)")
        print("=" * 70)
        print_detailed_analysis(fixed_usable[0])

        if len(fixed_usable) > 1 and fixed_usable[1]['total_crosstalk'] < fixed_usable[0]['total_crosstalk'] + 0.01:
            print("\n" + "=" * 70)
            print("SECOND BEST (for comparison)")
            print("=" * 70)
            print_detailed_analysis(fixed_usable[1])

    # Re-sort by: min binder spacing (descending), then crosstalk (ascending)
    usable_results.sort(key=lambda r: (-calculate_min_binder_on_spacing(r), r['total_crosstalk']))

    # Show top 5
    print("\n" + "=" * 70)
    print("TOP 5 CONFIGURATIONS (max binder spacing, then min crosstalk)")
    print("=" * 70)

    for i, result in enumerate(usable_results[:5]):
        inversions = result['inversions']
        min_spacing = calculate_min_on_spacing(result)
        min_binder_spacing = calculate_min_binder_on_spacing(result)
        print(f"\n#{i+1}: Invert {inversions if inversions else 'none'}")
        print(f"    Total crosstalk: {result['total_crosstalk']:.4f}")
        print(f"    Min binder ON-ON spacing: {min_binder_spacing}nm")
        print(f"    Min overall ON-ON spacing: {min_spacing}nm")

        # Show wavelength layout compactly
        wls = [(cfg['on'], f"{n}+") for n, cfg in result['config'].items()]
        wls += [(cfg['off'], f"{n}-") for n, cfg in result['config'].items()]
        wls_sorted = sorted(wls)
        layout = " | ".join(f"{wl}{lbl}" for wl, lbl in wls_sorted)
        print(f"    Layout: {layout}")

    # Detailed analysis of the best usable config
    print("\n" + "=" * 70)
    print("DETAILED ANALYSIS OF OPTIMAL CONFIGURATION")
    print("=" * 70)
    print_detailed_analysis(usable_results[0])

    # Compare to original
    print("\n" + "=" * 70)
    print("COMPARISON: ORIGINAL CONFIGURATION")
    print("=" * 70)
    original = evaluate_configuration((0, 0, 0, 0, 0), use_suppressors=True)
    print_detailed_analysis(original)

    # Find original's rank among usable
    original_rank = next(i for i, r in enumerate(usable_results) if r['inversion_bits'] == (0,0,0,0,0)) + 1
    print(f"\nOriginal configuration rank: #{original_rank} out of {len(usable_results)} usable configs")

    best = usable_results[0]
    if original['total_crosstalk'] > 0:
        improvement = (original['total_crosstalk'] - best['total_crosstalk']) / original['total_crosstalk'] * 100
        print(f"Improvement from optimal: {improvement:.1f}% reduction in crosstalk")

    # Print summary table of all usable configs
    print("\n" + "=" * 70)
    print("ALL USABLE CONFIGURATIONS RANKED")
    print("=" * 70)
    print(f"{'Rank':<5} {'Inversions':<25} {'Crosstalk':<12} {'Min Binder Spacing':<20}")
    print("-" * 70)
    for i, r in enumerate(usable_results):
        inv_str = ','.join(r['inversions']) if r['inversions'] else 'none'
        spacing = calculate_min_binder_on_spacing(r)
        print(f"{i+1:<5} {inv_str:<25} {r['total_crosstalk']:<12.4f} {spacing:<20}nm")

    return usable_results

if __name__ == "__main__":
    results = main()
