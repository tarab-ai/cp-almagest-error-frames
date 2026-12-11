# Paper: Ptolemy's star catalogue: the periodic errors are simpler in ecliptic coordinates near the ecliptic

Files: `paper.tex`, `paper.pdf`. Code: `../code/`.

## Sources
- Catalogue: Verbunt & van Gent 2012, CDS J/A+A/544/A31 (`code/data/ptolema.tsv`).
- Hipparcos main catalogue, V < 7, CDS I/239 (`code/data/hip_v7.tsv`).
- Working note: claude-thinking-space note 327 (12:52-12:55 local, 10 Dec 2026), code/almagest/eq1.py, eq2.py.

## Additions not in the notes
- Independent code (`code/frames.py`) uses IAU 2006 precession (Capitaine et al. 2003) instead of the note's Lieske angles.
- The relation to Duke DIO 12 §3, Pickering DIO 12 §4, Shevchenko 1990, Graßhoff 1990 and Evans 1987 (none cited in the note).

## Checks
- Residuals 345.91 / 352.73 (note: 345.96 / 352.74); the subsets agree to 0.05 deg². Obliquity variants 356.40 and 352.35. Median absolute deviations 0.301 / 0.242 / 0.294 / 0.237. sin 2η test 13.7 s.e. (note: 14.6, with the variance split computed differently).
- Quotations checked against saved texts: reports/priorart-1040/ptolemy/dio12.txt:1025-1029, 1084-1085, 1617-1619; ads_1990JHA....21..187S.txt:794-795; grasshoff1990.txt:6458-6459; ads_1987JHA....18..233E.txt:897, 1163-1165.

## Prior-work search
Read: Duke DIO 12 §3 (2002) and 'Hipparchus' coordinate system'; Pickering DIO 12 §4; Shevchenko JHA 21 (1990); Graßhoff (1990); Evans JHA 18 (1987) Parts 1-2; Hoffmann MAA 18 (2018); Verbunt & van Gent (2012); Dambis & Efremov (2000). Not obtained: S. M. Hoffmann, Hipparchs Himmelsglobus (2017), pp. 612-643; Rawlins DIO 4.1 (1994); Kalashnikov-Nosovsky-Fomenko (1993); Brandt et al. (2014). Classification: NEW as a quantitative frame comparison, as far as read. The conclusion that the procedure was ecliptic is already argued qualitatively in the literature.
