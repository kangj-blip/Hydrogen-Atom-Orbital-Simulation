# Hydrogen-Atom-Orbital-Simulation

My first deep delve into c++, with a 3D Hydrogen Atom Orbital Simulation with quantum physics based radial and angular position probability density calculations. I have also added a 2D Bohr Atom Simulation with photon absorption and emission, which I made in python before moving to c++.

web version coming soon.

<img width="753" height="599" alt="image" src="https://github.com/user-attachments/assets/45c19739-2f95-43df-8342-a0eb657bc982" />

# How it works
1. The hydrogen atom wavefunction's separation of variables give the radial and angular parts, which is calculated in `findRadial` and `findAngular`. Hydrogen orbitals changing according to the quantum numbers n, l, and m. I also calculate the associated Laguerre and Legendre polynomials for this.
2. Probability density and Cumulative Distribution Functions to generate particle positions.
3. Included Color intensity based on wavefunction magnitude and sign.
