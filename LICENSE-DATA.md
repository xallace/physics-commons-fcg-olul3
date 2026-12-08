# Data License, Provenance & Attribution (`fcg-olul-v2`)

All experimental fatigue crack growth test data and material/fracture parameters in
`data/nasa_ol_ul_v2.json` (LF-normalized SHA-256:
`b3bc30109824fb8aa3179df14a93d78a5e17fcf45c4cc3a29ddb609a02ba0443`) are transcribed
directly from U.S. Government Public-Domain NASA Technical Reports
(`distribution: PUBLIC`, `determinationType: GOV_PUBLIC_USE_PERMITTED` on NASA NTRS):

## 1. Scored Experimental Lives (70 M(T) Specimens: 9 CA + 36 OL + 25 OL+UL)

1. **Dawicke, D. S. (March 1997).** *Overload and Underload Effects on the Fatigue Crack
   Growth Behavior of the 2024-T3 Aluminum Alloy*. NASA Contractor Report `NASA-CR-201668`
   (NAS 1.26:201668), NASA Langley Research Center.
   NASA NTRS `19970015461`: https://ntrs.nasa.gov/citations/19970015461
   - Load-block definition: p. 2 & Fig. 2 (p. 5).
   - Source tables: Appendix Table 1 (pp. 8: 6 CA + 18 OL specimens) and Table 2
     (p. 9: 17 distinct OL+UL specimens excluding the `S_UL = 0` rows already tabulated in Table 1).

2. **Phillips, E. P. (January 1999).** *Periodic Overload and Transport Spectrum Fatigue
   Crack Growth Tests of Ti62222STA and Al2024T3 Sheet*. NASA Technical Memorandum
   `NASA/TM-1999-208995`, NASA Langley Research Center.
   NASA NTRS `19990025560`: https://ntrs.nasa.gov/citations/19990025560
   - Load-block definition: p. 3 & Fig. 3 (p. 15).
   - Source tables: Table 1 (p. 7: tensile properties YS & UTS for Ti62222STA at RT/350 °F and
     NASA Langley Al 2024-T3 sheet), Table 3 (p. 9: 3 CA + 18 OL Ti62222STA specimens at RT
     and 350 °F), Table 4 (p. 10: CA-precracked apparent fracture toughness at RT: `89.4` and
     `92.3 ksi√in`, mean `90.85 ksi√in`), and Table 5 (p. 10: 8 OL+UL Ti62222STA specimens).

## 2. Independent Constant-Amplitude (CA) & Fracture Material Parameters

All parameters below come from separate constant-amplitude or static fracture reports,
strictly independent of the 61 scored variable-amplitude lives (`1 ksi√in = 1.098843425 MPa√m`):

3. **Hudson, C. M. (August 1969).** *Effect of Stress Ratio on Fatigue-Crack Growth in
   7075-T6 and 2024-T3 Aluminum-Alloy Specimens*. NASA Technical Note `NASA TN D-5390`,
   NASA Langley Research Center.
   NASA NTRS `19690025326`: https://ntrs.nasa.gov/citations/19690025326
   - Al 2024-T3 (0.090-in L-T sheet): Forman CA exponent `m = 3.38` across all `R >= 0` (p. 8)
     and residual-static-strength apparent toughness `k_c = 56.6 ksi√in` (`62.2 MN/m^(3/2)`,
     mean of 17 tests, p. 8 & Table III(b)).

4. **Newman, J. C., Jr. (April 1999).** *Analyses of Fatigue Crack Growth and Closure Near
   Threshold Conditions for Large-Crack Behavior*. NASA Technical Memorandum
   `NASA/TM-1999-209133`, NASA Langley Research Center.
   NASA NTRS `19990041101`: https://ntrs.nasa.gov/citations/19990041101
   - Al 2024-T3 sheet (`R = 0`): `ΔK_th ≈ 3.0 MPa√m = 2.73 ksi√in` (p. 13).

5. **Smith, S. W. & Piascik, R. S. (March 2001).** *Fatigue Crack Growth Characteristics
   of Thin Sheet Titanium Alloy Ti 6-2-2-2-2*. NASA Technical Memorandum
   `NASA/TM-2001-210830`, NASA Langley Research Center.
   NASA NTRS `20010032404`: https://ntrs.nasa.gov/citations/20010032404
   - 0.065-in Ti 6-2-2-2-2 sheet at 24 °C (RT): L-T & T-L Paris-regime exponent `m = 2.6`
     (p. 11, p. 16 & Fig. 17) and constant `R = 0.10` L-T threshold `ΔK_th = 2.79 MPa√m = 2.54 ksi√in`
     (Table VI, p. 20).
   - 0.065-in Ti 6-2-2-2-2 sheet at 177 °C (350 °F): T-L Paris-regime exponent `m = 2.2`
     (p. 11 & Fig. 18; L-T and T-L are nearly identical in cross-rolled sheet, pp. 3 & 16) and
     constant `R = 0.10` T-L threshold `ΔK_th = 3.11 MPa√m = 2.83 ksi√in` (Table V, p. 20).

6. **Brewer, W. D., Bird, R. K. & Wallace, T. A. (1996).** *Titanium Alloys and Processing
   for High Speed Aircraft*. NASA Langley Research Center.
   NASA NTRS `20040110434`: https://ntrs.nasa.gov/citations/20040110434
   - Documents non-decreasing / increasing toughness from 24 °C to 177 °C (350 °F) for thin-sheet
     HSCT titanium alloys (p. 3), supporting use of the measured RT value `K_c = 90.85 ksi√in`
     (Phillips 1999 Table 4) as a documented conservative floor at 350 °F.

## 3. Published Comparison & Baseline Model References (Public Domain)

7. **Newman, J. C., Jr. (March 1997).** *Prediction of Crack Growth under Variable-Amplitude
   Loading in Thin-Sheet 2024-T3 Aluminum Alloys*. NASA Langley Research Center.
   NASA NTRS `20040110410`: https://ntrs.nasa.gov/citations/20040110410
   - Source of vector-digitised FASTRAN-II curves in `literature/newman1997_fig4_fastran2.json`
     (Fig. 4, PDF p. 7).

8. **Johnson, W. S. (September 1980).** *Multi-Parameter Yield Zone Model for Predicting
   Spectrum Crack Growth*. NASA Technical Memorandum `NASA TM-81890`, NASA Langley Research Center.
   NASA NTRS `19800025270`: https://ntrs.nasa.gov/citations/19800025270
   - Source of shut-off overload ratio `B = S_so = 2.3` (`A = 1.0`, Table 1, p. 24) and underload
     retardation factor `1 / (1 - R_L)` with `R_L = S_UL / S_OL` (Eq. 8, pp. 11–14) used in
     `submissions/baseline_willenborg.py` and `submissions/baseline_mod_willenborg.py`.

All code in this repository is released under the MIT License.
