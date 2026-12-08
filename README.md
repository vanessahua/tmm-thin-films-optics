# TMM Calculator and Graph Visualiser

A Python implementation of the Transfer Matrix Method (TMM) for computing
the reflectance and transmittance of multilayer optical systems, with
interactive parameter sweeps.

## Context

Developed as my integrator research project in Natural Sciences at CEGEP,
combining mathematics and physics. The goal was to numerically predict how
unpolarized light behaves in systems of transparent layers, and to quantify
how reflectance (R) and transmittance (T) depend on physical parameters.
I now maintain it as a personal project during my Electrical Engineering studies.

## Overview

The TMM models electromagnetic wave propagation through stratified media.
For each interface, the Fresnel equations give the amplitude coefficients
(r, t) for s- and p-polarization. These are assembled into 2×2 interface
and propagation matrices, and multiplying them gives the total R and T of the stack.

**Assumptions:** coherent light, real and constant refractive indices (no
absorption or dispersion), unpolarized light modelled as R = (R_s + R_p) / 2.

You can define an arbitrary multilayer stack and plot how R and T respond to:

- Wavelength (in vacuum)
- Angle of incidence
- Refractive index of any medium
- Thickness of any internal layer
- Number of interfaces

## Features

- Interactive console menu to define the system and choose what to compute
- Single-point calculation of R and T for s-, p-, and unpolarized light
- Parametric sweeps plotted with Matplotlib
- Automatic analysis: extrema (wavelength and thickness sweeps), average
  oscillation period (thickness sweep), critical angle between the first and
  last medium (angle sweep)
- Complex-angle handling for total internal reflection and evanescent waves

## Installation

Requires Python 3.8+.

```bash
pip install numpy matplotlib
```

## Usage

```bash
python TMM_graph_analysis.py
```

```text
==========================================================
MAIN MENU
  1. Calculate reflectance and transmittance
  2. Plot a graph
  3. Quit
```

### Option 1: Single calculation
You are prompted for the wavelength (nm), the number of interfaces (≥ 1),
the refractive index of each medium, the thickness of each internal layer
(nm), and the angle of incidence (°). The program prints R and T for
s-polarized, p-polarized, and unpolarized light.

### Option 2: Parametric plot
Choose a parameter to sweep, then define the rest of the system as in Option 1.

| # | Parameter | Range | Points |
|---|-----------|-------|--------|
| 1 | Wavelength | 350–750 nm | 1000 |
| 2 | Angle of incidence | 0–89.9999° | 2000 |
| 3 | Layer thickness | 100–1000 nm | 900 |
| 4 | Refractive index | 1.0–4.0 | 500 |
| 5 | Number of interfaces | 1 to N (uses the first N−1 layers of your stack) | N |

### Example
```text
==========================================================
MAIN MENU
  1. Calculate reflectance and transmittance
  2. Plot a graph
Select the number corresponding to what you would like to do: 1
==========================================================
DEFINING THE OPTICAL SYSTEM...
Wavelength (nm): 700
Number of interfaces: 2
Refractive index of the first medium (n1): 1
Angle of incidence in degrees (theta1): 0
Refractive index of the medium 2 (n2): 1.5
Thickness of medium 2 in nm (d2): 300
Refractive index of the last medium (n3): 1
==========================================================
  REFLECTANCE AND TRANSMITTANCES
==========================================================
  Total relative reflected and transmitted intensities for s-polarization: Reflectance = 0.0959 and Transmittance = 0.9041
  Total relative reflected and transmitted intensities for p-polarization: Reflectance = 0.0959 and Transmittance = 0.9041
  Total relative reflected and transmitted intensities for unpolarized light: Reflectance = 0.0959 and Transmittance = 0.9041
```

## Validation

| Check | Expected | Result |
|-------|----------|--------|
| Air → glass (n = 1.5), 0° | R = 4 %, T = 96 % | R = 4 %, T = 96 % |
| Brewster angle, air → glass | R_p ≈ 0 at 56.31° | 56.31° |
| Quarter-wave AR coating (n1 = 1.00, n2 = 1.38 on n3 = 1.52, 550 nm, d ≈ 99.64 nm, theta1 = 0) | R ≈ 1.26 % | R = 1.26 % |

The model was also compared with experimental reflectance data from Tiwari et al. (2023) with the 
the calibration of 0.85 of the spectrometer with varying wavelength and refractive index, giving an
RMSE of 0.0393 against the 0.05 threshold set in that study.

## Limitations and possible improvements

- No absorption: a complex refractive index would extend it to lossy materials.
- Coherent regime only: this fails for thick substrates, which would need an incoherent treatment.
- No dispersion: n is constant across wavelength. n(λ) could be added.
- Fixed sweep ranges and a console-only interface.

## References

- Peatross, J., & Ware, M. (2015). *Physics of Light and Optics*. Brigham Young University.
- Leonelli, R., & Bianchi, A. (2010). *Optique et ondes électromagnétiques*. Université de Montréal.
- Tiwari, A., et al. (2023). *A spectroscopic reflectance-based low-cost thickness measurement system* 
*for thin films: development and testing*. MDPI. (https://www.mdpi.com/1424-8220/23/11/5326)
- Feynman, R. P. (1985). *QED: The Strange Theory of Light and Matter*. Princeton University Press.
- Roussel, J. (2025). Notion de cohérence. Femto-physique. (https://femto-physique.fr/optique/coherence.php)
- COMSOL Multiphysics. *Total Internal Reflection Thin-Film Achromatic Phase Shifter*. 
(https://www.comsol.com/model/total-internal-reflection-thin-film-achromatic-phase-shifter-tirtf-aps-42511)

## License
This project is licensed under the MIT License — See LICENSE file for details
