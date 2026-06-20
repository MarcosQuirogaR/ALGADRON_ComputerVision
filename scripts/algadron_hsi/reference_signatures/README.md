# Reference signature library

Seven literature reference spectra, one per target benthic class, used **only** to
assign class names to endmembers *after* they have been extracted
(`algadron_hsi/labeling.py`). They never enter the unmixing itself: the MNF
transform, the VCA vertex search and the FCLS abundance solve see nothing but the
scene's own pixels.

Each file holds 25 wavelength/reflectance pairs spanning 400–1000 nm, linearly
interpolated onto the sensor grid at load time. Matching is by spectral angle,
which is invariant to overall brightness, and is restricted to 400–1000 nm so that
no extrapolated tail contributes.

| Class | File | Representative taxa / surface | Diagnostic feature | Source |
|---|---|---|---|---|
| Green algae | `green_algae.json` | *Ulva lactuca*, *Cladophora* | Chlorophyll *a*/*b* trough near 670 nm, steep red edge, high NIR plateau | Dekker 2001; Hochberg & Atkinson 2003 |
| Brown algae | `brown_algae.json` | *Fucus*, *Saccharina*, *Laminaria* | Fucoxanthin absorption near 490 nm, green peak near 570 nm | Fyfe 2004; Garcia et al. 2013 |
| Red algae | `red_algae.json` | *Corallina*, *Gracilaria*, *Porphyra* | Phycoerythrin/phycocyanin, peak near 570 nm, deep 680 nm trough | Dring 1981; Koh et al. 2020 |
| Seagrass | `seagrass.json` | *Zostera marina*, *Cymodocea nodosa* | Chlorophyll absorption softened by the overlying water column | Fyfe 2004; Turpie 2000 |
| Sediment | `sediment.json` | Sandy/silty substrate | Broad featureless rise from blue to NIR | Hochberg & Atkinson 2003 |
| Water | `water.json` | Clear coastal/estuarine water | Low VNIR reflectance, slight blue maximum | Mobley 1994; IOCCG (partly synthetic) |
| Foam | `foam_whitecap.json` | Sea foam, breaking waves | Very high, nearly flat VNIR reflectance | Frouin et al. 1996 |

## Interpreting a match

The assignment is solved as a one-to-one linear assignment minimising the total
matching angle, so it returns a class for **every** endmember regardless of how
poor the fit is. Matches wider than `labeling.MAX_MATCH_ANGLE_DEG` (15°) are
therefore flagged as unsupported and reported as unassigned rather than asserted:
a 60°-wide "match" to the water spectrum is evidence that no water-like vertex was
present in the scene, not evidence of water.

The library is deliberately coarse. It is a naming aid, not a validation
reference, and agreement with it is not an accuracy assessment.
