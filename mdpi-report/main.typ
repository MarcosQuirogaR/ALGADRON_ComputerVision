#import "mdpi_template.typ"
#import "@preview/physica:0.9.3"

#show: mdpi_template.template.with(
  title: [Recognising Intertidal Macroalgae with UAV Hyperspectral Imaging: From Controlled Plots to the Shore],
  authors: (
    (
      name: "Pedro Orgeira Crespo",
      institution: "atlanTTic Research Center, Universidade de Vigo, 36310 Vigo, Spain",
      city: "Vigo",
      country: "Spain",
      mail: "porgeira@uvigo.es",
      corresponding: true,
    ),
    (
      name: "Fernando Aguado Agelet",
      institution: "Telecommunication Engineering School, Universidade de Vigo, 36310 Vigo, Spain",
      city: "Vigo",
      country: "Spain",
      mail: "faguado@uvigo.es",
    ),
    (
      name: "Marcos Quiroga Rodríguez",
      institution: "Escola de Enxeñaría Aeroespacial, Universidade de Vigo, Campus de Ourense, 32004 Ourense, Spain",
      city: "Ourense",
      country: "Spain",
      mail: "marcos.quiroga@uvigo.gal",
    ),
  ),
  date: (
    year: 2026,
    month: "December",
    day: 5,
  ),
  keywords: (
    "hyperspectral imaging",
    "unmanned aerial vehicle",
    "macroalgae",
    "species classification",
    "controlled experiment",
    "temporal transfer",
    "open-set recognition",
    "spectral unmixing",
  ),
  doi: "10.3390/rs-preprint",
  venue-abbrv: [_Remote Sens._],
  venue-link: "https://www.mdpi.com/journal/remotesensing",
  abstract: [
    UAV hyperspectral imaging can map intertidal macroalgae at centimetre scale, but species maps need labelled spectra, and accuracies measured within one scene say little about another day.
    We laid out mounds of four macroalgae, _Ulva_ spp. and _Codium_ spp. (green) and _Saccorhiza polyschides_ and _Gongolaria baccata_ (brown), on a tarp following a rotating plan, and flew them five times in four weeks with a Resonon Pika-L sensor (400–900 nm, 1 cm).
    Mounds were located automatically, and classifiers were always tested on a visit they never saw.
    On brightness-normalised spectra, a support vector machine labelled 82 of 90 mounds correctly (pixel accuracy 0.87, 95% interval 0.81–0.93; kappa 0.83) and all 13 mounds of a second flight line, while the spectral angle mapper reached 0.66.
    Seven mounds contradicted the plan consistently; without them, 82 of 83 mounds were correct.
    We then transferred the model to a beach survey at Praia da Ladeira (Spain, 2 cm).
    With an open-set rule that leaves unfamiliar or mixed pixels unlabelled, the model identified the purest emergent vegetation as brown algae, consistent with label-free pigment indices, and the plots showed which spectral features transfer to the shore (pigment absorption) and which call for shore-specific training (near-infrared structure).
  ],
  details: [
    *Academic Editor:* anonymous.

    Received: -- \
    Revised: -- \
    Accepted: -- \
    Published: --

    #v(4pt)
    *Correspondence:* porgeira\@uvigo.es

    #v(4pt)
    *Publisher's Note:*
    MDPI stays neutral with regard to jurisdictional claims in published maps
    and institutional affiliations.

    *Copyright:* © 2026 by the authors.
    Submitted to _Remote Sensing_ for possible open access publication
    under the terms and conditions of the Creative Commons Attribution (CC BY) license
    (#link("https://creativecommons.org/licenses/by/4.0/")).
  ],
)

// ── Document-wide settings for the body ──────────────────────────────────────
#set heading(numbering: "1.")
#set math.equation(numbering: "(1)")
// Continuous line numbering, required by the journal for peer review.
#set par.line(numbering: "1", number-margin: right)
#show figure.where(kind: table): set figure.caption(position: top)
// Three-line tables: rules above and below the header and below the last row.
#set table(
  stroke: (x, y) => (
    top: if y == 0 { 0.8pt } else { 0pt },
    bottom: if y == 0 { 0.6pt } else { 0pt },
  ),
  inset: 4.5pt,
)
#show figure.where(kind: table): it => {
  block(stroke: (bottom: 0.8pt), inset: (bottom: 0pt), it)
}

= Introduction

Intertidal macroalgae support primary production, carbon storage and habitat for many coastal species, and they respond quickly to nutrient load, heat stress and physical disturbance @rossiter2020uav @diruit2024comparison.
This makes them useful indicators of coastal condition, but also hard to monitor: canopies change within weeks, they are only exposed for a few hours at low tide, and field surveys by quadrat are slow and cover little ground.
Satellites map kelp forests and floating algae over large areas @mora2020kelp, but their pixels are metres to decametres across, while an exposed shore changes at the scale of centimetres.
Unmanned aerial vehicles (UAVs) fill this gap: they fly on demand inside the tidal window and reach ground sampling distances (GSDs) of a few centimetres @colomina2014uas.

Imaging spectrometers carried by UAVs add contiguous narrow bands to this resolution @adao2017hyperspectral.
The three macroalgal groups differ in their pigments: green algae (Chlorophyta) show a clear reflectance peak near 550 nm, between the absorption bands of chlorophylls _a_ and _b_, brown algae (Phaeophyceae) absorb across 450–540 nm because of fucoxanthin, and red algae (Rhodophyta) carry phycobilins @smithalberte1994absorption @kutser2006seaweed.
Recent UAV studies use these differences to separate the three groups, and in some cases species within the Fucales, with reported accuracies above 90% @rossiter2020uav @douay2022hyperspectral @diruit2024comparison.

Two problems limit how far these results carry.
The first is labels.
A supervised classifier needs spectra of known species, and collecting them on the shore inside a tidal window is slow and uncertain, since the thalli of different species overlap and mix with sand and water.
Most studies therefore train and test on polygons drawn in the same image, often on the same day.
The second problem is transfer.
Pigment content, water content and canopy thickness change with light history, season and time out of the water @smithalberte1994absorption @kutser2006seaweed, and the illumination and calibration also change from one flight to the next.
When the training and test pixels come from the same scene, and often from the same patch, an accuracy figure measures how well the classifier interpolates inside one acquisition, not how well it recognises a species on another day @roberts2017cv.

In an earlier analysis within this project we followed the unsupervised route at Praia da Ladeira, a sandy beach in the Ría de Vigo (Spain).
That chain (noise-whitened vertex extraction, consensus over resamples, sub-pixel unmixing and a residual test for missing endmembers) produced a defensible estimate of vegetated cover, but could name its vegetation classes only as "vegetation-like" because the literature references it relied on are too similar to separate groups, let alone species.
The present paper adds the missing ingredient: labelled spectra of four common Galician macroalgae, acquired with the same sensor under controlled but realistic conditions.

We built a controlled plot of 15 m by 2 m on a dark tarp and laid out mounds of _Ulva_ spp. (green), _Codium_ spp. (green, siphonous), _Saccorhiza polyschides_ (brown kelp) and _Gongolaria baccata_ (brown fucoid) following a written plan, and flew it five times between 24 September and 20 October 2026, with a new layout of the species each time.
Because each visit was mounted, flown and calibrated on its own day, the visits act as independent test sets: a classifier trained on four visits and tested on the fifth faces the real changes between days, and pixels of the same mound never appear on both sides of the split.
A second flight line over the first visit, calibrated separately, gives an extra check of repeatability on an alternative scene.

The objectives of this paper are:
(i) to locate every mound automatically in the hyperspectral mosaics and link it to the mounting plan;
(ii) to measure how well the four species can be separated when training and test come from different days, at the pixel and at the mound level, and to compare five common classifiers;
(iii) to test the segmentation on the alternative scene;
(iv) to transfer the classifier to the beach survey, with an open-set rule that leaves unfamiliar spectra unlabelled, and to check the transferred maps against simple, physically interpretable band ratios.
Every accuracy reported here comes from a visit or a scene that the model did not see during training, and whose labels did not influence the choice of training data.

= Materials and Methods

== Sensor and Platform <sec:platform>

Both campaigns used the same imaging system: a Resonon Pika-L push-broom spectrometer (300 bands, 370.5–1006.7 nm, ≈2.1 nm sampling, 17 mm lens) on a DJI M350 RTK quadcopter, with an auxiliary battery and onboard storage for the sensor and real-time kinematic (RTK) positioning from a DJI D-RTK 2 base station.
ANFACO-CECOPESCA converted the raw line scans into orthorectified surface-reflectance mosaics (SpectrononPro Stage-5 product), stored as float32 cubes in ENVI band-interleaved-by-pixel (BIP) format on WGS-84 / UTM 29N (EPSG:32629).
@tab:acq lists the settings of each campaign.
All plot flights followed the same 42 m line, as automatic waypoint missions on V02–V05 and in manual positioning mode on V01. The M350 RTK flight logs (decoded with dji-log-parser 0.9) give, over the 15 m passes of the five visits, a height of 14.8–15.2 m above the take-off point, a ground speed of 0.4–0.5 m/s, pitch between −6° and +1° and roll within ±3° (95% of records), and a fixed RTK solution throughout. The sensor footprint was 4.56–4.58 m wide on every visit and the flight axis deviated from a straight line by 0.12–0.50 m (standard deviation).

#figure(
  caption: [Acquisition settings of the two campaigns. Local times (CEST), speeds and solar angles cover all passes at the survey height recorded in the UAV flight logs of each campaign.],
  table(
    columns: (auto, 1fr, 1fr),
    align: (left, left, left),
    [*Parameter*], [*Controlled plots (Ourense)*], [*Beach (Praia da Ladeira)*],
    [Sensor], table.cell(colspan: 2)[Resonon Pika-L, 300 bands, 370.5–1006.7 nm, 17.6° field of view],
    [Platform, positioning], table.cell(colspan: 2)[DJI M350 RTK, D-RTK 2 mobile base],
    [Dates], [24 Sep, 1, 13, 15 and 20 Oct 2026], [17 Apr 2026],
    [Flights used], [5 principal + 1 alternative pass], [2 blocks (A, B)],
    [Altitude, speed], [15 m AGL, 0.4–0.5 m/s], [30 m, 0.9–1.1 m/s],
    [Mosaic grid (GSD)], [1 cm], [2 cm],
    [Calibration], [Resonon panel (12% and 24%), per day and per pass], [Reference panel in Block B],
    [Scene content], [Mounds of four species on a dark tarp], [Sand, water, wrack, emergent algae],
    [Local time], [11:28–13:33], [11:19–12:17],
    [Solar zenith, azimuth], [45–65°, 134–164°], [44–53°, 112–126°],
    [Wind], [light (not measured)], [not measured],
  ),
) <tab:acq>

== Controlled-Plot Campaign <sec:plots>

The plots were laid out on a 15 m by 2 m dark-green woven weed mat on flat ground near Ourense (Galicia, Spain).
The mat gives a uniform, dark and spectrally distinct background, so that every vegetated pixel on it belongs to a mound.
It was divided into five blocks along its length, P01 (south) to P05 (north), with two rows of two positions each: A and B in the northern row, C and D in the southern row, A and C on the western side.
Each block thus holds four mound positions, twenty in total.

Four species, all common on Galician shores, were collected fresh for every visit: _Ulva_ spp. (SP1, sheet-like green algae), _Saccorhiza polyschides_ (SP2, a large brown kelp), _Codium_ spp. (SP3, dark-green spongy siphonous algae) and _Gongolaria baccata_ (SP4, a brown fucoid, formerly _Cystoseira baccata_).
_Ulva_ and _Codium_ were identified to genus and the two brown algae to species; for brevity, the four taxa are called species in the rest of the paper.
They were chosen to cover two green and two brown species, with one pair (_Ulva_ and _Codium_) sharing the main chlorophylls but differing strongly in structure; _Codium_ also carries the carotenoid siphonaxanthin, which absorbs in the green.
In every block the four positions hold the four species once, and the order changes between blocks and between visits following a written mounting plan (version 1.0.8), so that a species never stays in the same place.
The plan of the first visit (V01) used 60 cm mounds and varied the condition per block (control, thin layer, thick layer, light and moderate sand cover); visits V02 to V05 used 50 cm mounds of medium thickness with no sand.
@fig:plots shows the six scenes with the planned species of every detected mound.

Five principal flights (V01–V05), one per visit, form the main data set.
The delivery also includes a second flight line over V01 (V01 alt.), flown about 20 minutes before the principal pass and calibrated on its own panel.
Both passes see the same mounds, so the alternative scene is not a new sample of the species; it tests whether a segmentation trained elsewhere gives the same answer on a second, separately calibrated acquisition of the same objects.

#figure(
  image("figures/sp_fig_plots.png", width: 100%),
  caption: [
    The controlled plots in the six scenes (42.314° N, 7.812° W), rotated so that the tarp runs south (bottom) to north (top); the arrows show grid north (UTM 29N) and the scale bar applies to every panel.
    True-colour composite (640, 550 and 460 nm) with the contour of every detected mound coloured by the species in the mounting plan.
    Block labels P01–P05 are shown for V01 and V02.
    Dashed contours mark the seven mounds whose spectra contradict the plan (@sec:audit).
    V01 holds only 13 of its 20 planned mounds, and V01 alt. is a second flight line over the same mounds.
  ],
) <fig:plots>

== Beach Survey <sec:beach-site>

The beach data are those of our earlier unsupervised analysis.
Praia da Ladeira is a sandy beach where the Río Miñor flows into the inner Ría de Vigo between Panxón and Baiona (42.114° N, 8.827° W).
At low spring tide it uncovers patches of green and brown macroalgae, beach-cast wrack, wet sand and standing water.
Two adjacent flights were made in one low-tide window on 17 April 2026: Block A (capture zones 4–21; 5.94 M surveyed pixels) and Block B (capture zones 27–44; 6.02 M surveyed pixels).
Block A was flown first, at the lowest water; the tide was already rising during Block B.
During the same window the emergent algae were inspected on foot, which confirmed that green, brown and red thalli were present.
This inspection was qualitative and did not produce labelled spectra.
@fig:field_campaign shows the platform and the site.

#figure(
  image("figures/fig_field_campaign.png", width: 100%),
  caption: [
    Field campaign at Praia da Ladeira (Ría de Vigo).
    (a) Low-tide deployment on the uncovered beach.
    (b) The Resonon Pika-L under the DJI M350 RTK, with auxiliary battery and onboard storage.
    (c) Controller showing a fixed RTK solution before launch.
    (d) Emergent macroalgae beside a reference reflectance panel.
  ],
) <fig:field_campaign>

#figure(
  image("figures/sp_fig_workflow.png", width: 100%),
  caption: [
    Processing chain.
    Top: on the controlled plots, mounds are located in the mosaics and linked to the mounting plan, and five classifiers are trained and tested on visits they never saw (LOVO: leave-one-visit-out; ALT: alternative pass of V01); mounds flagged by the label audit are left out of training.
    Bottom: the SVM trained on the five principal visits is applied to the vegetated pixels of the beach mosaics with an open-set rule, and its output is checked with physical indices that use no labels.
  ],
) <fig:workflow>

== Locating the Mounds <sec:mounds>

Mounds were located directly in the hyperspectral mosaics, with no manual digitising.
Each mosaic was first decimated to a 2 cm grid for this step, and three masks were built from spectral angles, which do not depend on brightness:

+ *Tarp.* The mat is the largest dark object in the scene (reflectance at 650 nm below 0.08) whose spectrum differs from the surrounding soil by more than 15°.
+ *Mounds.* Inside the tarp, a pixel belongs to a mound when its spectrum differs from the median tarp spectrum by more than 20°. The mask is cleaned with a 3×3 median filter, a small opening and closing, and hole filling.
+ *Grid.* The long axis of the tarp gives a local south–north frame. Rows of mounds are tracked from the southern edge with the expected spacing (1.40 m in V01 and 1.15 m elsewhere, with 1.70 m between blocks), and the two columns are found by splitting the across-tarp positions into two groups.

Each detected object is matched to the nearest free position of the grid, and its species is read from the plan.
A position with no compact object (fill ratio above 0.5, elongation below 2.5, area above 0.05 m#super[2]) is recorded as absent.

For classification, the 2 cm masks were brought back to the native 1 cm grid and eroded by 3 cm, so that only core pixels, away from the mixed edge with the tarp, carry a species label.
Background samples of tarp and soil (6000 pixels per scene) were drawn as two extra classes for the segmentation maps of @sec:segmaps.

== Spectral Features <sec:features>

Each spectrum was cut to 400–900 nm, where the sensor signal is strongest, and the oxygen A-band (755–772 nm) was removed because its depth changes with illumination path.
Adjacent bands were averaged in pairs (≈4 nm), giving 114 features.
Finally, each spectrum was divided by its own mean.
This brightness normalisation keeps the shape of the spectrum, where the pigment and structure information lies, and removes most of the overall brightness differences caused by illumination, view angle, canopy thickness and calibration on different days.
We also tested raw reflectance, but kept the normalised shape since the goal is transfer between days and sites.

== Classifiers <sec:classifiers>

Five classifiers of increasing flexibility were compared, all from scikit-learn @pedregosa2011sklearn:

- *SAM*: spectral angle to the mean spectrum of each species @kruse1993sam, with no other training. It is the usual baseline in hyperspectral mapping.
- *LDA*: linear discriminant analysis on the first 40 principal components of the standardised features.
- *RF*: random forest with 300 trees and a minimum of three samples per leaf @breiman2001rf.
- *SVM*: support vector machine with a radial basis kernel, $C = 10$ and default kernel width, on standardised features @cortes1995svm @melgani2004svm.
- *MLP*: multilayer perceptron with two hidden layers (128 and 64 units), weight decay $10^(-3)$ and early stopping.

Settings were fixed before testing and not tuned on the test visits.
To keep each species equally weighted, training sets were balanced by random sampling: 10 000 pixels per species drawn from the pooled training visits (2500 per species and training visit on average), the same pixels for all five classifiers of a fold.

== Validation Protocols <sec:validation>

Neighbouring pixels of one mound are almost copies of each other, so a random split of pixels into training and test sets would give an inflated accuracy @roberts2017cv.
We therefore split by visit:

- *Leave-one-visit-out (LOVO).* For each of the five principal visits, the model is trained on the other four and tested on all mound pixels of the held-out visit. The five test sets are then pooled. Since every visit was mounted with fresh material, flown and calibrated on its own day, this tests transfer across days.
- *Alternative scene (ALT).* The model is trained on the principal scenes and tested on the alternative pass of V01. We report it twice: with V01 in training (same mounds, new flight and calibration, a repeatability test) and without V01 (fully independent of the test mounds).

Accuracy is reported at two levels.
At the pixel level we give overall accuracy (OA), macro-averaged F#sub[1] score and Cohen's kappa.
At the mound level each mound receives the majority label of its core pixels, and mound accuracy is the share of mounds whose majority label equals the plan.
The mound level is closer to how the maps would be used, since a patch of algae, not a single pixel, is the unit of interest.

== Checking the Labels Against the Image <sec:audit>

The species labels come from the mounting plan, and the plan was drawn up before each visit; no as-built record of the mounting was available.
A plan is not a measurement, and a few positions may have been swapped or filled with another species when material ran short.
To find such cases, a mound was flagged as a probable deviation only when three different classifiers (SVM, RF and LDA), each trained on other visits with the plan labels, all disagreed with the plan, and the SVM majority held at least 80% of the mound's pixels.
Flagged mounds were never relabelled; they were only removed from training.
To keep the test visit out of this decision, the audit was nested inside the leave-one-visit-out test: for each held-out visit, it was run with an inner leave-one-visit-out over the four training visits only, and the flagged training mounds were removed before the final models were trained.
The list of flagged mounds discussed in @sec:res-audit comes from the same rule applied once over all five visits.
All accuracies are reported both on all mounds (labels as planned) and on the mounds not in that list; the second figure is an upper bound, since the list was set by classifier agreement.

== Segmentation Maps <sec:segmaps>

Full maps of every scene were produced with six classes (four species, tarp and soil).
Each scene was segmented by a model that never saw it: the principal scenes by the LOVO model of their own fold, and the alternative scene by a model trained on V02–V05 only.
The SVM was applied to every 2 cm pixel within 0.8 m of the tarp, and each mound was scored by the majority class over its full footprint, edges included.

== Transfer to the Beach <sec:transfer>

On the beach there is no labelled reference, so the transfer was designed to fail safely and to be checkable.

*Vegetation mask.* Only pixels with NDVI ≥ 0.25, the model-free threshold of the unsupervised analysis (@sec:unsup), were classified.

*Open-set rule.* A classifier trained on four species will assign every input to one of them, including red algae, seagrass, wrack or wet sand, which it has never seen @scheirer2013openset.
We therefore modelled each species as a Gaussian in the space of the first 20 principal components of the training features, and computed the squared Mahalanobis distance $d^2$ of each pixel to the class predicted by the SVM.
The rejection threshold is the 99th percentile of $d^2$ over correctly classified pixels of held-out visits (LOVO), so it is set by how much the species vary from day to day, not by the beach.
Pixels beyond it are labelled _unknown_.
The final beach model was trained on all five principal visits, excluding the flagged mounds.

*Label-free checks.* Two checks need no field labels.
First, the mean spectral shape of the beach pixels assigned to each species was compared with the mean shape of that species in the plots, by spectral angle.
Second, three band ratios with a clear physical meaning were computed for each beach class and compared with the distribution of the same species in the plots:
the green-peak index $"GPI" = R_555 \/ ((R_490 + R_670)\/2)$, high for the chlorophyll-_b_ green peak;
the brown-algae index $"BAI" = (R_570 - R_520)\/(R_570 + R_520)$, which responds to fucoxanthin absorption near 520 nm;
and the near-infrared slope $"NIRS" = R_860 \/ R_760$, which separates the rising near-infrared plateau of the thick brown thalli from the flat plateau of the green ones.
If the classifier transferred well, each beach class should fall inside the plot range of its own species.
These checks use no labels, so they test the transferred maps independently of the classifier.

== Unsupervised Reference Analysis of the Beach <sec:unsup>

The beach mosaics were first analysed without labels, and that analysis is summarised here because it provides the vegetation mask and the cover figures against which the species maps are read.
The chain (details in the released code) is:
a minimum noise fraction (MNF) transform with the noise covariance from shift differences @green1988mnf, keeping components with eigenvalue above 1.5 (16 for Block B);
vertex component analysis @nascimento2005vca repeated over 30 half-samples of the scene and clustered into seven consensus endmembers, each reported with its recovery frequency over the replicates @bateson2000bundles @somers2011variability @meinshausen2010stability;
fully constrained least-squares abundances @heinz2001fcls with the per-pixel relative reconstruction residual kept as a test of model adequacy;
and a composition-resolved cover, where the mean abundance of each endmember is weighted by its own vegetation content on the two-endpoint NDVI scale @gutman1998fractional @carlson1997ndvi.
Endmembers were named by spectral angle against a library of seven literature references @hochberg2003benthic @kutser2006seaweed @smithalberte1994absorption.

== Implementation <sec:impl>

All processing is in Python 3.13 with NumPy 2.5, SciPy 1.18, scikit-learn 1.9 and Matplotlib 3.11.
The cubes are read through a memory map in row blocks of a fixed byte budget (256 MiB), so memory use does not grow with the size of the mosaic.
Every script has a fixed random seed, and the full pipeline, from mound location to beach maps, runs in about three hours on an AMD Ryzen 7 5800X (8 cores) with 32 GB of RAM.


= Results <sec:results>

== Mound Detection <sec:res-mounds>

The automatic localisation found 90 mounds in the five principal scenes and 13 in the alternative scene (@fig:plots).
V02 to V05 hold 18, 20, 20 and 19 mounds of the 20 planned, and the missing positions (V02 P04C and P05A, V05 P03D) show only bare tarp in the true-colour images.
V01 holds 13: the northern block P05 and three other positions were not mounted on that day, which agrees with the larger, condition-varied mounds of the V01 plan.
The two passes over V01 gave exactly the same set of 13 occupied positions, an independent check of the localisation since the alternative scene was flown and calibrated separately.
Every contour in @fig:plots lies on a single mound, and in every visit the contours planned as _Ulva_ fall on the bright green mounds, which confirms the orientation of the plan on the tarp.
Mound areas on the 2 cm mask ranged from 0.14 to 0.38 m#super[2] (median 0.29 m#super[2]).
After the 3 cm erosion, the principal scenes supply 201 402 labelled 1 cm pixels (27 548 to 48 853 per visit) and the alternative scene 25 012.

== Spectral Signatures of the Four Species <sec:res-spectra>

The four species have distinct spectra, and the differences agree with their pigments and structure (@fig:spectra).
_Ulva_ is the only species with a clear green peak near 555 nm, and its near-infrared plateau is high and flat.
_Codium_, although also a green alga, is dark in the whole visible range, with a steep red edge and the highest near-infrared plateau of the four.
The two brown species are dark in the visible, absorb near 520 nm (fucoxanthin) and show a near-infrared reflectance that keeps rising up to 900 nm instead of a flat plateau; _Saccorhiza_ shows a small reflectance shoulder near 645 nm that _Gongolaria_ lacks.
After dividing each spectrum by its mean (@fig:spectra b), the species become four well separated shapes, and the shapes of one species are very similar from one visit to the next (@fig:spectra c), while the absolute reflectance varies by up to a factor of two between mounds and days.
The two brown species are the closest pair, and _Ulva_ is the species whose near-infrared shape varies most between visits.

#figure(
  image("figures/sp_fig_spectra.png", width: 100%),
  caption: [
    Spectra of the four species in the five principal visits (core pixels of mounds not flagged in @sec:res-audit).
    (a) Median reflectance with interquartile range, and the tarp for reference.
    (b) Median shape after dividing every spectrum by its own mean, the feature used by the classifiers.
    (c) The same shape computed for each visit separately: one line per species and visit.
    Grey guides mark 540, 675 and 705 nm.
  ],
) <fig:spectra>

== Labels That Contradict the Plan <sec:res-audit>

Seven of the 90 principal mounds (7.8%) were flagged as probable deviations from the plan (@tab:flagged).
In each case the three classifiers, trained on the other four visits, disagreed with the plan, and the SVM gave the same label to at least 89% of the mound's pixels.
The true-colour images support this: three mounds planned as _Codium_ or _Saccorhiza_ are bright green, as _Ulva_ is, and the others are dark mounds without the texture of the planned species (@fig:gallery).
The flagged mounds are not random.
All seven lie in the two northern blocks (P04 and P05) of the last three visits, and five of them were planned as _Codium_.
This pattern is what one expects if the last mounds of a visit were filled with whatever material was left, and it supports reading the flags as mounting deviations rather than classifier errors.
We could not confirm them, since the as-built mounting record was not available to us, so the flagged mounds keep their plan labels in all "all-mound" figures below.

#figure(
  caption: [Mounds whose spectra contradict the mounting plan. _Votes_ is the share of the mound's core pixels given the SVM label by the leave-one-visit-out model.],
  table(
    columns: (auto, auto, auto, auto, auto, auto),
    align: (left, left, left, left, left, right),
    [*Visit*], [*Position*], [*Planned*], [*SVM*], [*RF / LDA*], [*Votes*],
    [V03], [P05B], [_Saccorhiza_], [_Ulva_], [_Ulva_ / _Ulva_], [1.00],
    [V03], [P05D], [_Codium_], [_Ulva_], [_Ulva_ / _Ulva_], [1.00],
    [V04], [P04C], [_Codium_], [_Gongolaria_], [_Gongolaria_ / _Gongolaria_], [0.89],
    [V04], [P05B], [_Codium_], [_Ulva_], [_Ulva_ / _Ulva_], [0.99],
    [V05], [P04C], [_Codium_], [_Gongolaria_], [_Gongolaria_ / _Gongolaria_], [0.97],
    [V05], [P05A], [_Saccorhiza_], [_Gongolaria_], [_Gongolaria_ / _Gongolaria_], [0.94],
    [V05], [P05B], [_Codium_], [_Saccorhiza_], [_Gongolaria_ / _Saccorhiza_], [0.95],
  ),
) <tab:flagged>

#figure(
  image("figures/sp_fig_gallery.png", width: 100%),
  caption: [
    True-colour crops (0.8 m × 0.8 m) of every principal mound, grouped by the species in the plan.
    Red frames mark the seven flagged mounds of @tab:flagged.
    Note the bright green mounds planned as _Saccorhiza_ and _Codium_.
  ],
) <fig:gallery>

== Classification Across Days <sec:res-lovo>

@tab:models and @fig:accuracy give the leave-one-visit-out results, with the label audit nested in each fold.
With the plan labels taken as they are, the SVM reaches a pooled overall accuracy of 0.872 (95% interval 0.81–0.93 from a bootstrap over mounds), a macro F#sub[1] of 0.865 and a kappa of 0.827, and assigns 82 of the 90 mounds (91.1%, Wilson interval 83–95%) to their planned species.
Its accuracy per held-out visit is 0.879 ± 0.071 (mean ± standard deviation over the five visits).
Seven of the eight wrong mounds are the flagged ones; on the 83 mounds that were not flagged, the SVM reaches 0.948 overall accuracy (0.92–0.97), 0.950 macro F#sub[1] and 0.929 kappa, and gets 82 of 83 mounds right.
These "unflagged" figures are an upper bound, since the flags were set by classifier agreement, and we treat the all-mound figures as the main result.
The single remaining error is V05 P04D, planned as _Saccorhiza_ but bright green in the image (@fig:gallery) and classified as _Ulva_.
The audit over all five visits did not flag it, but one of the nested audits (the fold that holds out V04) did; it may be an eighth deviation, but we count it as an error.
Running the audit outside the folds, as a single pass over all visits, gives the same 82 of 90 mounds and an overall accuracy of 0.873, so the nesting changes nothing in practice.

SAM, which only measures the angle to the mean of each species, reaches 0.660 overall accuracy and is the least accurate model on every visit (@fig:accuracy a): the four species are not separated by a single mean shape when the data come from different days.
LDA (0.812), RF (0.839), MLP (0.865) and SVM (0.872) all do much better.
The SVM is the most accurate model on four of the five visits, and the MLP on V04 by 0.3 points; MLP and SVM are within one point of each other and RF three points lower, differences smaller than the spread between visits, and the four models give the same mound accuracy.
Accuracy drops from the first visits to the last (SVM 0.94 for V01, 0.95 for V02, 0.87 for V03, 0.85 for V04 and 0.78 for V05), and most of this drop comes from the flagged mounds, which hold 10–16% of the pixels of V03–V05 and are almost entirely classified as another species.
Training on the plan labels without any audit gives an SVM overall accuracy of 0.845; removing the flagged mounds from training raises it to 0.872, which shows that the few deviations harmed the model when they were trusted.

The confusion matrix (@fig:accuracy b) shows where the errors fall.
_Ulva_ is recognised in 99.5% of its pixels and _Gongolaria_ in 92%, the rest of _Gongolaria_ going to _Saccorhiza_.
_Saccorhiza_ is recognised in 82% of its pixels, with 9% called _Gongolaria_ and 9% _Ulva_, the latter from the bright green mounds planned as _Saccorhiza_.
_Codium_ is recognised in only 71% of its pixels, but almost all its errors come from the five flagged mounds planned as _Codium_: on the unflagged mounds it is recognised in 99% of its pixels, so the two greens, which differ strongly in structure, are separated as easily as a green from a brown.
On the unflagged mounds, 69% of the remaining pixel errors fall between the two brown species, and the per-species F#sub[1] scores are 0.977 for _Ulva_, 0.892 for _Saccorhiza_, 0.991 for _Codium_ and 0.941 for _Gongolaria_.

#figure(
  caption: [Accuracy of the five classifiers on held-out data.
    LOVO: leave-one-visit-out with the label audit nested in each fold, pooled over the five principal visits; _all_ uses the plan labels for all 90 mounds, _unflagged_ excludes the seven mounds of @tab:flagged; _visits_ is the mean ± standard deviation of the overall accuracy over the five held-out visits.
    ALT: test on the alternative pass of V01, training with or without the V01 principal scene.
    Mound accuracy is the share of mounds whose majority label equals the plan (90 mounds for LOVO all, 83 unflagged, 13 for ALT).
  ],
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right, right, right, right, right),
    table.header(
      [], table.cell(colspan: 4)[*LOVO, all mounds*], table.cell(colspan: 2)[*LOVO, unflagged*], table.cell(colspan: 2)[*ALT, OA*], [*ALT*],
      [*Model*], [*OA*], [*mF#sub[1]*], [*Visits*], [*Mound*], [*OA*], [*Mound*], [*with V01*], [*w/o V01*], [*Mound*],
    ),
    [SAM], [0.660], [0.648], [0.67 ± 0.12], [0.822], [0.713], [0.892], [0.714], [0.711], [0.692],
    [LDA], [0.812], [0.803], [0.82 ± 0.08], [0.911], [0.882], [0.988], [0.874], [0.876], [1.000],
    [RF], [0.839], [0.834], [0.85 ± 0.06], [0.911], [0.910], [0.988], [0.808], [0.775], [1.000],
    [MLP], [0.865], [0.859], [0.87 ± 0.07], [0.911], [0.940], [0.988], [0.902], [0.886], [1.000],
    [SVM], [0.872], [0.865], [0.88 ± 0.07], [0.911], [0.948], [0.988], [0.877], [0.870], [1.000],
  ),
) <tab:models>

#figure(
  image("figures/sp_fig_accuracy.png", width: 100%),
  caption: [
    (a) Pixel overall accuracy of each classifier on each held-out visit (plan labels, all mounds).
    (b) Confusion matrix of the SVM, pooled over the five held-out visits, for all 90 mounds with their plan labels; each row sums to 100%.
  ],
) <fig:accuracy>

== Test on the Alternative Scene <sec:res-alt>

On the alternative pass of V01, the SVM trained on all five principal scenes reaches 0.877 overall accuracy, and 0.870 when V01 is left out of training (@tab:models).
The small difference shows that the model does not rely on having seen the same mounds: an independent model, trained only on V02–V05, gives almost the same answer.
At the mound level, LDA, RF, MLP and SVM classify all 13 mounds correctly in both settings (Wilson interval 77–100%, since 13 mounds are few), while SAM gets 9 of 13.
The pixel accuracy on the alternative pass (0.87–0.88) is below that on the principal V01 scene (0.94).
This scene was flown along a different line on the same day, with its own panel calibration and view geometry; @fig:segmaps shows that the extra errors are thin streaks along the bright wrinkles of the tarp and specks inside the mounds, rather than whole mounds changing class.

== Segmentation Maps <sec:res-segmaps>

@fig:segmaps shows the full six-class maps, each produced by a model that never saw the scene.
The tarp and the soil around it are mapped cleanly, and every mound appears as a compact patch of one dominant species.
Mixed pixels at the mound edges, which were excluded from training, are mostly given the species of the mound, with a few specks of the other brown species inside the brown mounds.
Outside the tarp, the green specks on the soil are weeds and grass, which the model calls _Ulva_ because it has no class for land plants; inside the tarp, the bright wrinkles of the alternative scene produce thin false streaks.
Both are reminders that a closed set of classes will name anything it is shown, which is the problem the open-set rule addresses on the beach.
Scored over the full mound footprints, edges included, the maps assign the planned species to 82 of the 90 principal mounds; the errors are the seven flagged mounds and V05 P04D, the same eight mounds missed by the pixel-level test (@sec:res-lovo).
On the alternative scene, segmented by a model trained only on V02–V05, 12 of the 13 mounds are correct; the exception is P02C, a _Saccorhiza_ mound lying on a bright, striped band of the mosaic (visible in @fig:plots), which the map calls _Gongolaria_.

#figure(
  image("figures/sp_fig_segmaps.png", width: 100%),
  caption: [
    Six-class segmentation of each scene by an SVM that never saw it: the principal scenes by the leave-one-visit-out model of their fold, and V01 alt. by a model trained on V02–V05 only.
    The percentage under each title is the share of mounds whose majority class over the full footprint equals the plan.
    Compare with the plan in @fig:plots; scale and north as in @fig:plots.
  ],
) <fig:segmaps>

== The Beach: Unsupervised Reference <sec:res-unsup>

The unsupervised analysis provides the frame for the species maps.
A model-free NDVI threshold (NDVI ≥ 0.25) marks 4.31% of the surveyed area of Block B (103.9 m#super[2]) and 4.37% of Block A as vegetated (@fig:ndvi).
On Block B, the endmember set found by the consensus search first left the standing water of the rising tide unexplained: the mean relative residual was 0.264 and 7.4% of the pixels were reproduced to less than half their signal.
Adding a water endmember taken from the darkest near-infrared pixels lowered these to 0.191 and 0.07%, and the composition-resolved vegetated cover became 4.86%, close to the model-free 4.31% (@tab:reconcile).
None of the vegetation endmembers could be given a functional group: the literature references are within 2.6–6.9° of each other over the full range, and the green-algae endmember (9.0° from its reference) was recovered in only 5 of 30 replicates.
This is the limit that the controlled plots are meant to remove.

#figure(
  image("figures/fig_ndvi_hero.png", width: 100%),
  caption: [Block B of the beach survey (42.114° N, 8.827° W; north up, UTM 29N).
    (*a*) True-colour orthomosaic; the small blue rectangle near the centre is the reference panel.
    (*b*) NDVI from $-0.2$ to $0.8$.
    (*c*) Pixels with NDVI ≥ 0.25, the vegetation mask used for the species maps.
  ],
) <fig:ndvi>

#figure(
  caption: [Vegetated cover of Block B by the estimators of the unsupervised analysis, all on the same surveyed mask of 6 019 241 pixels (2408 m#super[2]).
    $bold(M)$ is the consensus endmember set ($p = 7$) and $bold(M)'$ the same set completed with a water endmember.
  ],
  table(
    columns: (1.8fr, auto, auto),
    align: (left, right, right),
    [*Estimator*], [*Cover (%)*], [*Area (m#super[2])*],
    [NDVI ≥ 0.25, model-free], [4.31], [103.9],
    [NDVI two-endpoint sub-pixel, model-free], [3.77], [90.9],
    [$bold(M)$: hard-label area of vegetated classes], [14.27], [343.6],
    [$bold(M)$: abundance sum of vegetated classes], [31.52], [758.9],
    [$bold(M)'$: abundance sum of vegetated classes], [8.37], [201.5],
    [$bold(M)'$: composition-resolved, NDVI scale], [*4.86*], [*117.0*],
  ),
) <tab:reconcile>

== The Beach: Species Recognition <sec:res-beach>

Applied to the 259 725 vegetated pixels of Block B and the 259 676 of Block A, the full-spectrum SVM with the open-set rule ($d^2$ threshold 90.4, from held-out visits) leaves 46.8% and 36.8% of them as _unknown_ (@tab:beach).
Among the accepted pixels, _Saccorhiza_ dominates in both blocks (45.0% and 53.6% of all vegetated pixels), followed by _Gongolaria_ (4.0% and 7.0%), with small shares of _Ulva_ and _Codium_.
The two blocks, flown over the same shore in the same low-tide window, give similar proportions.
The mean shapes of the beach pixels assigned to _Codium_ and _Gongolaria_ lie within 3.5° and 10° of their plot means, but those assigned to _Ulva_ and _Saccorhiza_ lie 14–16° away, far more than the day-to-day spread of these species in the plots.

#figure(
  caption: [Species recognised on the vegetated pixels (NDVI ≥ 0.25) of the beach, as a share of the vegetated pixels and as area, with the full-spectrum SVM and the open-set rule.
    The last two rows give the same shares for the purest pixels only (NDVI ≥ 0.65), from a random sample of 60 000 vegetated pixels per block.
  ],
  table(
    columns: (1.5fr, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right),
    [*Block, pixels*], [_*Ulva*_], [_*Saccorhiza*_], [_*Codium*_], [_*Gongolaria*_], [*Unknown*],
    [A, all vegetated (%)], [1.7], [53.6], [0.9], [7.0], [36.8],
    [A, area (m#super[2])], [1.8], [55.7], [0.9], [7.3], [38.2],
    [B, all vegetated (%)], [2.5], [45.0], [1.7], [4.0], [46.8],
    [B, area (m#super[2])], [2.6], [46.8], [1.8], [4.1], [48.6],
    [A, NDVI ≥ 0.65 (%)], [0.6], [65.9], [2.6], [21.4], [9.5],
    [B, NDVI ≥ 0.65 (%)], [0.8], [62.5], [5.5], [12.4], [18.8],
  ),
) <tab:beach>

#figure(
  image("figures/sp_fig_beach_spectra.png", width: 100%),
  caption: [
    Mean brightness-normalised shape (the 114 classifier features) of the beach pixels accepted as each species (black; dotted: Block A, dashed: Block B), against the mean (coloured line) and the 5–95% range (band) of the unflagged mound pixels of the five principal visits.
    The angle between the beach and plot mean shapes is given above each panel; the gap near 760 nm is the removed O#sub[2]-A band.
    _Codium_ and _Gongolaria_ keep their plot shape, while the beach pixels labelled _Ulva_ and _Saccorhiza_ have a flatter near-infrared plateau than their plot counterparts.
  ],
) <fig:beach_spectra>

#figure(
  image("figures/sp_fig_openset.png", width: 100%),
  caption: [
    Open-set distance $d^2$ (squared Mahalanobis distance to the predicted species, PCA-20 space).
    (a) Distribution for pixels of the held-out plot visits classified correctly (grey) or wrongly (dashed), and for vegetated beach pixels of the least pure (NDVI 0.25–0.35) and purest (NDVI ≥ 0.65) bins, Blocks A and B pooled; the red line is the rejection threshold, the 99th percentile of the held-out correct pixels.
    (b) Median and interquartile range of $d^2$ per NDVI bin for each block, against the interquartile range of the held-out correct plot pixels (grey band).
    Beach pixels from a random sample of 60 000 vegetated pixels per block.
  ],
) <fig:openset>

The label-free checks explain these numbers (@fig:beach).
First, most beach pixels are much less pure than any pixel in the plots.
In the plots, 95% of the mound pixels of every species have NDVI above 0.56; on the beach, 68–69% of the vegetated pixels have NDVI below 0.65, where thalli share the 2 cm pixel with wet sand and water.
The share rejected as _unknown_ stays at 63–73% for NDVI below 0.45 and then falls with purity, to 9–19% for NDVI ≥ 0.65 (@fig:beach c).
Second, the pigment indices of the beach move toward the brown species as the pixels become purer.
At NDVI ≥ 0.65, the brown-algae index reaches 0.15 (Block A) and 0.20 (Block B), against plot medians of 0.18 for _Saccorhiza_, 0.22 for _Gongolaria_, 0.13 for _Codium_ and 0.06 for _Ulva_, while the green-peak index stays at 1.30–1.36, far below that of _Ulva_ (2.14).
The purest beach vegetation is therefore clearly not _Ulva_-like.
In Block B its pigment indices fall in the range of the brown species; in Block A they fall in the overlap between the browns and _Codium_, whose carotenoid siphonaxanthin also absorbs in the green, so the indices alone do not separate a brown from a _Codium_-like signal there.
Third, the near-infrared slope does not follow.
At all purity levels it stays at 1.0–1.2, the value of the green species in the plots, and far from the 1.7–1.9 of the piled brown mounds.
This is a difference in structure, not in pigment, and it is the reason why the beach pixels labelled _Saccorhiza_ lie 14° from their plot mean.

To separate the pigment signal from the structure, we repeated the test with an SVM that sees only 400–700 nm (72 features), with the same protocol.
In the plots this visible-only model is less accurate than the full one (leave-one-visit-out overall accuracy 0.834 with plan labels and 0.906 on unflagged mounds, against 0.873 and 0.949 for the full model with the same single audit), and nearly all the loss is between the two brown species (F#sub[1] 0.82 for _Saccorhiza_ and 0.88 for _Gongolaria_); green and brown are still told apart in 97.8% of the pixels.
On the beach it agrees with the full model at group level: 96–97% of the accepted vegetated pixels, and 99% of the purest ones, are brown.
Within the brown group the split depends on the near-infrared (@sec:discussion): among the purest pixels, the full model calls 75% (Block A) and 83% (Block B) of the brown pixels _Saccorhiza_, the visible-only model 55% and 64%.
The visible-only model also rejects almost nothing (0.04–0.4% of vegetated pixels), because without the near-infrared most mixed spectra fall close to some species; the open-set rule therefore needs the full range to be useful.

#figure(
  image("figures/sp_fig_beach.png", width: 100%),
  caption: [
    Transfer of the species model to the beach.
    (a) A 10 m × 10 m window of Block B, the one with the most vegetated pixels (north up).
    (b) Labels from the full-spectrum SVM with the open-set rule on pixels with NDVI ≥ 0.25 (grey: rejected as unknown).
    (c) Share of unknown pixels (grey) and of each species, by NDVI bin, for Block A (light) and Block B (dark).
    (d–f) Median of three physical indices of the beach vegetated pixels per NDVI bin (black), against the median (line) and interquartile range (band) of each species in the controlled plots.
    The beach pigments (d, e) approach the brown species as pixels become purer, but the near-infrared slope (f) stays at the level of the green species.
  ],
) <fig:beach>

= Discussion <sec:discussion>

== What the Controlled Plots Show

The main result of the plots is that four common macroalgae, two green and two brown, can be told apart from UAV hyperspectral data with a model trained on other days.
With no tuning on the test data and with the labels taken from a written plan, a standard SVM labels 91% of the mounds of an unseen visit correctly, and 99% of the mounds whose spectra do not contradict the plan.
The error rate per pixel is higher, about 13% with plan labels, but it concentrates in the flagged mounds and in the brown pair, and a majority vote over a patch removes most of the rest.

Three choices made this transfer possible.
The first is the split by visit.
A random split of pixels would have put neighbours of the same mound on both sides and reported a near-perfect accuracy that says little about another day @roberts2017cv.
Our split includes everything that changes between flights: fresh material, different mounding, a new panel calibration, different sun and wind.
The second is the brightness normalisation.
Dividing by the mean removes the day-to-day changes in overall brightness, and @fig:spectra c shows that the shapes that remain are stable across visits.
The third is a classifier that can draw non-linear boundaries.
SAM, which uses one mean shape per species, loses 21 points of accuracy against the SVM, because each species occupies a cloud of shapes rather than a single direction.
LDA, RF, MLP and SVM differ by only a few points, so the choice among them matters much less than the features and the validation.

The confusions follow the biology.
_Saccorhiza_ and _Gongolaria_ share their pigments and both have thick, layered thalli, and they account for most of the pixel errors on the unflagged mounds.
_Ulva_ and _Codium_ share their main chlorophylls but differ completely in structure, a thin sheet against a spongy mass of tubes, and on the unflagged mounds they are almost never confused.
_Codium_ also carries siphonaxanthin, so part of this separation may be pigment; still, the near-infrared shapes of the two greens (@fig:spectra) show that structure is a useful signal at this scale, a point we return to on the beach.

The label audit deserves a comment.
A plan is the usual source of labels in controlled experiments, and it is rarely checked.
Here 7 of 90 mounds contradict the plan in a way that three classifiers agree on and the true-colour images support, and they cluster where substitutions are most likely.
Trusting those labels cost about three points of accuracy (0.845 against 0.872); nesting the audit inside the folds, so that the test visit never decides which training mounds are removed, gives the same result as a single audit. Reporting only the "clean" figure would overstate the result.
We therefore report both, and we recommend that controlled-plot campaigns keep a photographic as-built record of every mound.

== What Transfers to the Shore

The plots make it possible to separate what the classifier carries to the beach from what the beach adds.
A classifier trained on four species always answers with one of them; the open-set rule removes that bias by leaving unlabelled about 40% of the vegetated beach pixels, those farther from their predicted species than 99% of the correctly classified held-out plot pixels.
The rule behaves as intended.
At 2 cm, a beach pixel with NDVI 0.3 holds a small fraction of algae on wet sand, while the plot mounds filled their pixels completely, and rejection falls below 20% as the pixels become purer, so the rule acts mainly on mixtures.

For the purest pixels, the plots provide a label-free check of the transferred labels.
The pigment indices of the beach move away from _Ulva_ and toward the brown species, so the dominance of brown labels agrees with a physical signal that the classifier was not asked about directly, and two models built on different spectral ranges agree on a brown-dominated emergent vegetation on this shore in April, consistent with the brown thalli seen during the field inspection.
The plot spectra also correct the literature library of the unsupervised analysis, against which 98–100% of the vegetated beach pixels are closer to the green than to the brown reference in the 450–700 nm range: those references are too coarse to separate the groups, and sensor-matched plot spectra resolve them.
In Block A the indices are also compatible with _Codium_, and fucoxanthin-bearing diatom films or wrack, absent from the plots, would give a similar signal; the group-level result is therefore best read as brown-dominated vegetation with a possible minor contribution of these materials.

Within the brown group, the plots identify which part of the spectrum carries the species information and how it changes on the shore.
The pigment signal transfers: the visible range alone keeps the brown group on the beach.
The near-infrared structure, which separates _Saccorhiza_ from _Gongolaria_ in the plots, is shaped by canopy geometry.
Piled mounds several centimetres thick scatter light many times and raise reflectance toward 900 nm, while beach thalli lie in thin wet layers on sand, where the near-infrared plateau is lower and flatter, and the sand in mixed pixels flattens it further.
Consistently, removing the near-infrared changes the _Saccorhiza_–_Gongolaria_ split on the beach by about 20 points while leaving the brown group unchanged.
The transferred brown-species proportions are therefore an estimate tied to the plot structure, and the specific training data that would make them a measurement are clear: thin, single-layer thalli on wet sand.
The same applies to season (plots in September–October, beach in April) and to red algae, present on the beach but not in the plots, which the open-set rule currently leaves unlabelled or assigns to the nearest class.

== Recommendations for the Next Campaign

The results point to three practical changes.
First, the plots should include thin, single-layer mounds on wet sand next to the thick ones, so that the training data cover the structure seen on the shore.
The V01 plan already varied thickness and sand cover, and V01 is still among the two visits with the best accuracy, so this variation does not make the plot data harder to use.
Second, red algae and the most common wrack material should be added as classes, so that the open-set rule is left for truly unknown material.
Third, a small set of beach patches should be identified on foot and photographed during the flight, to provide a direct test of the transferred labels.
With these additions, the plots would become a reusable spectral library tied to the sensor, instead of a one-off experiment.

== Relation to Prior Work

Supervised UAV studies of intertidal seaweeds report overall accuracies of 88–95% for dominant species @rossiter2020uav @diruit2024comparison @douay2022hyperspectral.
Our pixel accuracy (0.87 with plan labels, 0.95 without the flagged mounds) falls in the same range, but under a stricter protocol: no test visit contributed any training pixel, and the alternative scene was also tested with a model that never saw its mounds.
To our knowledge, controlled plots with a rotating layout and a leave-one-visit-out test have not been used before to measure the day-to-day transfer of a macroalgal species classifier.
The open-set rule follows the general idea of rejecting inputs outside the training distribution @scheirer2013openset, and the difficulty of moving from plots to the beach is a case of domain shift, well known in remote sensing @tuia2016domain; what the plots add is the ability to see which part of the spectrum transfers (the pigments) and which does not (the structure).

= Conclusions <sec:conclusions>

We built controlled plots with mounds of four common Galician macroalgae, two green (_Ulva_ spp., _Codium_ spp.) and two brown (_Saccorhiza polyschides_, _Gongolaria baccata_), on a dark tarp, flew them five times with a UAV hyperspectral sensor, and used the result to train and test species classifiers across days.
The main conclusions are:

+ The mounds can be located and linked to the mounting plan automatically from the hyperspectral mosaics, and the result is repeatable on a second, separately calibrated flight line.
+ With brightness-normalised spectral shapes (400–900 nm), an SVM trained on four visits labels 91% of the mounds of the fifth visit correctly using the plan labels (pixel accuracy 0.872, 95% interval 0.81–0.93, kappa 0.827), and 99% of the mounds whose spectra agree with the plan.
  LDA, RF and MLP perform similarly, within the spread between visits; SAM is 21 points worse.
+ On the alternative scene, all 13 mounds are classified correctly even when the model has never seen them.
+ Apart from the mounds that contradict the plan, most errors are between the two brown species; the two greens are separated as easily as a green from a brown.
+ Seven of the 90 mounds contradict the plan in a consistent way. Excluding them from training raised accuracy, and reporting with and without them gives an honest range.
+ On the beach, an open-set rule leaves about 40% of the vegetated pixels unlabelled, mostly mixed pixels at 2 cm. The purest beach vegetation is labelled as brown algae, in agreement with label-free pigment indices and with a visible-only model. The plots show that the pigment signal transfers directly, while the near-infrared structure that separates the two brown species depends on canopy geometry, so species proportions on the shore require training thalli in their natural, thin-layer form.

The plots turn a single unsupervised survey into a calibrated test of what UAV hyperspectral data can say about macroalgal species, and show where the next campaign should invest: thin mounds on wet sand, red algae and wrack in the training set, and a few identified patches on the shore.

#v(10pt)


#text(9pt)[
  *Author Contributions:* Conceptualisation, P.O.-C. and F.A.-A.;
  methodology, P.O.-C. and M.Q.-R.;
  software, M.Q.-R.;
  validation, M.Q.-R.;
  formal analysis, M.Q.-R.;
  investigation, M.Q.-R. and P.O.-C.;
  resources, F.A.-A.;
  data curation, M.Q.-R.;
  writing—original draft preparation, M.Q.-R.;
  writing—review and editing, P.O.-C. and F.A.-A.;
  visualisation, M.Q.-R.;
  supervision, P.O.-C. and F.A.-A.;
  project administration, F.A.-A.;
  funding acquisition, F.A.-A.
  All authors have read and agreed to the published version of the manuscript.

  *Funding:* This research received no external funding.

  *Institutional Review Board Statement:* Not applicable.

  *Informed Consent Statement:* Not applicable.

  *Data Availability Statement:* The processing pipeline and Typst source for this manuscript are openly available at #link("https://github.com/MarcosQuirogaR/ALGADRON_ComputerVision"). The hyperspectral orthomosaics analysed in this study are available from the corresponding author upon reasonable request.

  *Acknowledgments:* The authors thank the atlanTTic Research Center of the Universidade de Vigo and ANFACO-CECOPESCA for the orthomosaic processing. During the preparation of this manuscript, the authors used Claude (Anthropic, Claude Opus 5.5) for drafting and editing text, writing analysis code and preparing figures. The authors have reviewed and edited the output and take full responsibility for the content of this publication.

  *Conflicts of Interest:* The authors declare no conflicts of interest.
]

#v(6pt)

#text(9pt)[
  *Abbreviations*

  The following abbreviations are used in this manuscript:

  #table(
    columns: (auto, 1fr, auto, 1fr),
    align: (left, left, left, left),
    stroke: none,
    inset: 2.5pt,
    [ALT], [Alternative-scene test], [NDVI], [Normalised Difference Vegetation Index],
    [BAI], [Brown-Algae Index], [NIR], [Near-Infrared],
    [BIP], [Band-Interleaved-by-Pixel], [NIRS], [Near-Infrared Slope],
    [FCLS], [Fully Constrained Least Squares], [OA], [Overall Accuracy],
    [GPI], [Green-Peak Index], [RF], [Random Forest],
    [GSD], [Ground Sampling Distance], [RTK], [Real-Time Kinematic],
    [LDA], [Linear Discriminant Analysis], [SAM], [Spectral Angle Mapper],
    [LOVO], [Leave-One-Visit-Out], [SVM], [Support Vector Machine],
    [MLP], [Multilayer Perceptron], [UAV], [Unmanned Aerial Vehicle],
    [MNF], [Minimum Noise Fraction], [VCA], [Vertex Component Analysis],
  )
]

#set heading(numbering: none)
#bibliography("references.bib", title: "References", style: "mdpi.csl")

