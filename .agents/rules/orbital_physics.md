# Orbital Drag & Degradation Mechanics
When working on the spacecraft simulation engines in this codebase:

1. **ATOX Degradation (Area vs Thickness):** 
   - Never model sail area decay as an exponential function of itself. 
   - Use a **linear perforation model**: Area decays linearly as the material thickness is eroded by Atomic Oxygen (ATOX).
   - Ensure ATOX yield is always extracted dynamically from the `sc.sail.material` profile (e.g., `sc.sail.material.atox_yield`), not hardcoded via string matching.

2. **Secular Engine Stability:**
   - Conservative forces (like J2 Gravity) must be separated from dissipative forces (like Drag/SRP) during fast-forward secular integration. 
   - Do not allow conservative perturbations to artificially inject "phantom energy" or numerical noise that overrides micro-drag accelerations.
