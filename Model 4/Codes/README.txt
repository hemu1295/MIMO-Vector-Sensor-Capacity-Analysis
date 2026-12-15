Run scripts from this folder in MATLAB (R2019b or newer recommended).
1. vector_mimo_four_tests_snr
2. vector_mimo_four_tests_dense
3. vector_mimo_capacity_snr_sweep
4. vector_mimo_cca
simulate_vector_mimo is a callable function; symmetric_basis is required by all five.
Geometry: 20 wavelength array separation, 0.5 wavelength element spacing,
5 paths per link (one direct, four reflected), 20 total independent CN(0,1)
path gains for 2x2. Scatterers on perpendicular bisectors; 3D offsets.
Equal unsigned local angles, not equal global AoA/AoD vectors. PR*PT is
provisional, not a validated EM reflection law. Equal path weights, no
range-dependent attenuation. Additional site correlation is a synthetic
matrix transformation, not a geometric ray trace after transformation.
Test 3 varies symmetric scatterer positions, not independent angles.
Fixed channel uses all path gains equal to 1 in four-test scripts, as before.
CCA uses a fixed random channel and equal received SNR per port; capacity
uses equal total transmit power and nominal SNR. Test 4 is plug-in rate.
Scripts preserve original plotting and trial settings. MATLAB execution
not verified in this environment. Run in separate folder to avoid replacing
old MAT/CSV results. Do not compare old and new variance as angle-only change:
path gain independence and channel structure also changed.
