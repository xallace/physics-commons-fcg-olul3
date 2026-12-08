# Data License & Attribution

All experimental fatigue crack growth test data in `data/nasa_ol_ul_v1.json` are
transcribed directly from two U.S. Government Public-Domain NASA Technical Reports
(`distribution: PUBLIC`, `determinationType: GOV_PUBLIC_USE_PERMITTED` on NASA NTRS):

1. **Dawicke, D. S. (March 1997).** *Overload and Underload Effects on the Fatigue Crack
   Growth Behavior of the 2024-T3 Aluminum Alloy*. NASA Contractor Report `NASA-CR-201668`
   (NAS 1.26:201668), NASA Langley Research Center.
   NASA NTRS ID: `19970015461`
   URL: https://ntrs.nasa.gov/citations/19970015461
   - Source tables: Appendix Table 1 (Single Spike Overload, 24 specimens: 6 CA + 18 OL)
     and Table 2 (Single Spike Overload/Underload, 17 distinct OL+UL specimens excluding
     the `S_UL = 0` rows already tabulated in Table 1).

2. **Phillips, E. P. (January 1999).** *Periodic Overload and Transport Spectrum Fatigue
   Crack Growth Tests of Ti62222STA and Al2024T3 Sheet*. NASA Technical Memorandum
   `NASA/TM-1999-208995`, NASA Langley Research Center.
   NASA NTRS ID: `19990025560`
   URL: https://ntrs.nasa.gov/citations/19990025560
   - Source tables: Table 1 (Material tensile properties for Ti62222STA and Al2024T3),
     Table 3 (Periodic Overload Crack Growth Lives of Ti62222STA at RT and 350°F: 3 CA +
     18 OL specimens), Table 4 (Apparent fracture toughness values), and Table 5 (Periodic
     Overload/Underload Crack Growth Lives of Ti62222STA at RT and 350°F: 8 OL+UL specimens).

Total corpus: **70 verified experimental specimens** across 3 alloy/temperature series
(`9` CA calibration + `36` periodic overload + `25` periodic overload/underload = `61`
held-out variable-amplitude tests).

All code in this repository is released under the MIT License.
