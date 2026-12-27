# Helmholtz Equation Viewer — Part C

An English, dependency-free, static web application that solves the 1D acoustic Helmholtz equation in the browser.

## Run
Open `index.html` in a modern browser. Keep `style.css` and `script.js` in the same directory. No installation, web service, or external library is required.

## Deploy with GitHub Pages
1. Create a GitHub repository (e.g. `helmholtz-viewer`), public if your course requires a publicly accessible URL.
2. Upload **index.html, style.css, script.js, README.md** to the root of the repository, and commit them to the main branch.
3. Open repository Settings → Pages. Under Build and deployment, choose Deploy from a branch. Select main and / (root), then Save.
4. Wait for the deployment to finish; open the URL shown in Settings → Pages. Test it, then submit the live URL and repository URL. No build step is required.

## Model
P'' + k²P = 0, k = 2πf/c, with P(0)=P₀ and P(L)=0. The medium is homogeneous, stationary and lossless, with no interior sources. Frequency is in kHz, length in mm, speed in m/s and pressure in Pa; the solver converts to SI. The real non-resonant phasor yields p(x,t)=P(x)cos(2πft). The animation visualizes a single harmonic cycle at reduced speed, not a transient solver.

## Numerical implementation
Divide the domain into N equal intervals, apply the second-order central difference at all interior nodes, and solve the symmetric tridiagonal system A u = b (diagonal (kΔx)²−2, off-diagonal 1, b₁=−P₀). The code uses the discrete sine eigendecomposition of A. This is an FDM linear-system solution, not a sampling of the continuum formula. Eigenvalues are (kΔx)²−4sin²(mπ/(2N)), m=1,...,N−1. The direct transform has O(N²) time and O(N) storage.

## Verification
- Analytical solution: P(x)=P₀ sin(k(L−x))/sin(kL). The relative L2 error at all N+1 grid nodes must be below 1%.
- Grid refinement: recompute on 2N intervals, compare on matching N+1 coarse nodes using the fine solution as the reference; relative L2 error below 2%.
- Discrete equation residual: ||Au−b||₂ / ||b||₂ below 1e−8.
- Exact resonance (|sin(kL)| < 1e−10) is flagged as incompatible for nonzero P₀, and the curves are withheld. A discrete reciprocal condition estimate below 1e−12 suppresses the affected numerical solution. Near resonance and under-resolved wavelengths trigger warnings. Refinement near resonance can be non-monotonic.
- Low/intermediate/high presets illustrate kL ≪ 1, kL ~ 1 and kL ≫ 1. The displayed regime thresholds (0.5 and 10) and pass/fail tolerances are illustrative, not universal standards.
