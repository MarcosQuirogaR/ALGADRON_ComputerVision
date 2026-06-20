#import "mdpi_template.typ"
#import "@preview/physica:0.9.3"

#show: mdpi_template.template.with(
  title: [Quantifying the Evidence for Each Class in Unsupervised UAV Hyperspectral Mapping of Coastal Macroalgae],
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
    month: "August",
    day: 5,
  ),
  keywords: (
    "hyperspectral imaging",
    "unmanned aerial vehicle",
    "spectral unmixing",
    "endmember variability",
    "minimum noise fraction",
    "coastal macroalgae",
    "fractional cover",
  ),
  doi: "10.3390/rs-preprint",
  venue-abbrv: [_Remote Sens._],
  venue-link: "https://www.mdpi.com/journal/remotesensing",
  abstract: [
    Unsupervised unmixing is often the only route to cover mapping where no field spectra exist, but a geometric endmember search returns as many classes as requested and supplies no evidence for any of them.
    We surveyed a sandy shore at Praia da Ladeira (Baiona, Spain) with a UAV-borne Resonon Pika-L spectrometer (300 bands, 370–1007 nm) at 2 cm resolution, attaching three diagnostics to every reported class: recovery frequency over 30 half-sample replicates, separability from the rest of the set, and a residual testing whether the mixture model reproduces the pixels a class claims.
    The endmember matching a green-macroalgal reference to 9.0° is recovered in 5 of 30 replicates, while the endmember recovered in all 30 matches no reference within the acceptance threshold.
    The residual also catches a correctable defect: pure open-water pixels are absent from the exposed shore, so wet pixels are redistributed onto the darkest available endmembers, which carry positive NDVI and are named as vegetation.
    Supplying the missing endmember from the scene's own darkest near-infrared pixels lowers the mean residual from 0.264 to 0.191 and the unreconstructed fraction from 7.4% to 0.07%, and weighting abundance by endmember composition brings vegetated cover to 4.9%, against 4.3% from a model-free threshold and 14.3% from the uncorrected chain.
    Each diagnostic costs one resampling loop or one already-computed residual and applies to any geometric extractor.
  ],
  details: [
    *Academic Editor:* anonymous.

    Received: 5 August 2026 \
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

Coastal intertidal zones are among the most productive environments on Earth, and the macroalgal canopies they host support primary production, carbon sequestration and habitat provision, responding quickly to eutrophication, thermal stress and physical disturbance, making them useful as ecological indicators, but too dynamic for the labour-intensive, spatially sparse field surveys traditionally used to track them @rossiter2020uav @diruit2024comparison.
Satellite remote sensing offers a synoptic alternative, mapping kelp forests and floating-algae blooms at regional to global scale @mora2020kelp, but its metre-to-decametre resolution is coarse relative to the centimetre-scale patchiness of an exposed shore, and fixed revisit cycles rarely coincide with the narrow low-tide windows when these habitats are uncovered.
Unmanned aerial vehicles (UAVs) close this gap, flying on demand at GSDs of a few centimetres, and have become standard instruments for coastal habitat mapping @colomina2014uas.

Separating algal groups benefits from contiguous narrow-band sampling, which miniaturised imaging spectrometers have made practical from a UAV platform @adao2017hyperspectral: recent studies separate brown, red and green seaweeds, and even species within the Fucales, with reported accuracies above 90% @rossiter2020uav @douay2022hyperspectral @diruit2024comparison, exploiting chlorophyll absorption near 670 nm, the red edge near 700 nm, and the fucoxanthin absorption of the Phaeophyceae across 450–540 nm @smithalberte1994absorption.

Deploying this capability at a new site raises four methodological problems.
First, the supervised classifiers that report the highest accuracies need labelled training spectra, costly to collect inside a tidal window, transferring poorly between sites and seasons because pigment concentrations vary with light history and phenology @smithalberte1994absorption @kutser2006seaweed, and usually absent at a newly surveyed site, which motivates unsupervised methods that derive their signatures from the imagery.
Second, at 2 cm GSD the pixels along a receding waterline mix algae, water and sediment, so a single hard label per pixel is an incomplete description.
Third, push-broom visible and near-infrared (VNIR) cubes are strongly band-correlated and carry column-wise striping, which degrades any analysis that confounds variance with signal @jolliffe2016pca.
Spectral unmixing answers these three @keshava2002unmixing @bioucasdias2012unmixing: vertex component analysis (VCA) identifies the purest pixels without supervision @nascimento2005vca, fully constrained least squares (FCLS) recovers non-negative, sum-to-one abundance fractions @heinz2001fcls, and running both inside a minimum noise fraction (MNF) subspace, which orders components by signal-to-noise ratio rather than variance @green1988mnf, whitens the sensor noise.

The fourth problem is the subject of this paper: what such a chain is entitled to report, since an unsupervised chain returns exactly the number of classes it is asked for (a geometric vertex search always finds $p$ extreme pixels, names them if a reference library is supplied, and yields abundance maps for all of them). However, there is nothing in that output distinguishing an endmember that describes the surface from one that describes the particular pixels the search was shown, and no external criterion to make the distinction afterwards where no field spectra exist.
Two consequences follow that are usually treated separately.

The first is reproducibility, a form of endmember variability well studied in the unmixing literature: endmember bundles run an extractor over many subsets of a scene and cluster the results @bateson2000bundles @somers2011variability, and multiple endmember spectral mixture analysis lets the endmember set vary per pixel @roberts1998mesma.
Both address the effect of variability on the abundance estimate, whereas our concern is whether a class appears in the reported list at all, so we reuse the bundle construction and read a different quantity from it, the fraction of replicates in which each consensus endmember was recovered, which we call the recovery frequency and use as a reporting gate in the sense of stability selection @meinshausen2010stability.

The second consequence is completeness, which has received less attention: a vertex search cannot return a class whose pure pixels are absent from the scene, yet the sum-to-one constraint still requires every pixel to be expressed in the endmembers that were found, so the abundance a missing class would have carried is redistributed onto whichever recovered endmembers lie nearest it in the mixing space, and the resulting maps remain spatially coherent while describing a material composition the scene does not have.
On an exposed shore the missing class is open water, its abundance lands on the darkest endmembers available, and because those retain positive NDVI a descriptor-based naming step calls them vegetation.
We show that the per-pixel reconstruction residual detects this at no cost, that the gap closes by supplying the absent endmember from the scene's own extreme pixels, and that cover must then be read from each endmember's composition rather than from the footprint of the class that wins a per-pixel vote.

The work was carried out within the ALGADRON project; ANFACO-CECOPESCA performed the conversion of raw Pika-L line scans into corrected orthomosaics, from which this paper begins.
Our objectives are to formalise a noise-whitened unmixing chain whose endmember extraction is a consensus over resamples rather than a single run; to attach a recovery frequency, a separability margin and a model-adequacy residual to every class it reports; to use those diagnostics to detect and repair an incomplete endmember set and to report cover on a composition-resolved basis commensurable with a model-free index reference; and to characterise the computational envelope of the chain.

= Materials and Methods

== Study Area and Survey <sec:study>

The survey covered Praia da Ladeira, a sandy beach where the Río Miñor discharges into the inner Ría de Vigo between Panxón and Baiona (Galicia, north-western Spain; 42.114° N, 8.827° W).
The site is fully uncovered at low spring tides, revealing patchy assemblages of green and brown macroalgae, bare sand, standing water, beach-cast wrack and anthropogenic structures.
The regional species pool spans the three macroalgal functional groups, green Chlorophyta, brown Phaeophyceae and red Rhodophyta, with fucoid browns and the green _Ulva_ prevailing on the rocky and mixed substrates of the inner ría; seagrass is not a recorded component of this shore and appears in the reference library of @sec:naming as a distractor class only.
Pigment concentration and canopy cover follow a seasonal cycle here, with the green and red assemblages peaking from June to September, so the April acquisition captures an early-season state with low emergent cover.

Two UAV flights were flown in a single low-tide window on 17 April 2026 over the same strecth of shore, denoted Block A (capture zones 4–21) and Block B (capture zones 27–44, true-coloured in @fig:ndvi a), and being adjacent parts of one acquisition rather than independent surveys they are treated throughout as two views of one survey rather than as replication.

== Field Campaign and Platform <sec:platform>

Centimetre-scale mapping constrains georeferencing accuracy, radiometric consistency and flight geometry together: the platform was a DJI M350 RTK quadcopter carrying a Resonon Pika-L push-broom imaging spectrometer, which the airframe did not power, so an auxiliary lithium-polymer battery was fitted on the top deck and the raw line scans were written to an onboard drive.
Georeferencing used real-time kinematic (RTK) positioning, with a DJI D-RTK 2 mobile base station beside the launch point streaming differential corrections to the airframe and its geometry confirmed before each flight; we report the positioning mode rather than a measured accuracy, since no independent check points were surveyed, and a reference reflectance panel deployed during the flights appears in the Block B imagery and was used to derive a correction for the flights analysed here.
Flights were timed to the low-water window and planned as parallel strips with a nominal 30% side overlap at 2 cm GSD, and during the same window the emergent macroalgae were inspected in situ, confirming that green, brown and red thalli co-occurred on the beach; that reconnaissance was qualitative and supplied no labelled spectra to the workflow, and raw line scans were processed to an orthorectified surface-reflectance product with the manufacturer's Spectronon software and an ANFACO-CECOPESCA pipeline, then mosaicked per flight onto a common grid into float32 reflectance cubes in ENVI band-interleaved-by-pixel (BIP) format; @tab:acq summarises the full sensor, platform and orthomosaic specification, listing as not recorded those parameters that were not logged at the time.

#figure(
  caption: [Acquisition platform, sensor and orthomosaic specifications.
    Parameters marked _not recorded_ were not logged during the campaign.
  ],
  table(
    columns: (auto, 1fr),
    align: (left, left),
    [*Parameter*], [*Value*],
    [Aerial platform], [DJI M350 RTK quadcopter],
    [Imaging sensor], [Resonon Pika-L (push-broom VNIR spectrometer)],
    [Spectral range], [370.5–1006.7 nm],
    [Spectral bands], [300 (≈2.1 nm sampling)],
    [Cross-track samples], [900],
    [Field of view], [17.6°],
    [Maximum frame rate], [97 Hz],
    [Ground sampling distance], [2 cm],
    [Nominal side overlap], [30%],
    [Positioning], [RTK, DJI D-RTK 2 mobile base],
    [Reflectance product], [SpectrononPro Stage-5 orthomosaic (float32)],
    [Interleave / data units], [ENVI BIP / surface reflectance],
    [Coordinate reference system], [WGS-84 / UTM 29N (EPSG:32629)],
    [Acquisition date], [17 April 2026],
    [Flight altitude, speed], [30 m, 1 m/s],
    [Solar zenith angle, tidal height, sea state], [not recorded],
    [Georeferencing check-point RMSE], [not measured],
  ),
) <tab:acq>

#figure(
  image("figures/fig_field_campaign.png", width: 100%),
  caption: [
    Field campaign at Praia da Ladeira (Ría de Vigo).
    (a) Low-tide deployment on the uncovered beach, looking across the ría towards Baiona and the Cíes–Estelas islands.
    (b) The Resonon Pika-L integrated as an underslung payload on the DJI M350 RTK, with auxiliary battery and onboard storage.
    (c) Controller confirming a fixed RTK solution from the D-RTK 2 mobile base before launch.
    (d) In-situ reconnaissance of emergent macroalgae beside a reference reflectance panel, photographed during a separate flight.
  ],
) <fig:field_campaign>

Block A yields a mosaic of 3007 rows by 3638 columns (10.94 M pixels), of which 5 939 255 (54.3%) fall inside the imaged swath, and Block B yields 3103 rows by 3696 columns (11.47 M pixels), of which 6 019 241 (52.5%) are inside it, the remainder being no-data padding around the diagonal flight strips.
The large no-data fraction makes explicit pixel masking a prerequisite of every estimate, since fill pixels would bias the covariance and noise statistics later stages depend on.
Every fraction in this paper uses one denominator, the surveyed-pixel mask defined here, because index-derived and unmixing-derived coverage are otherwise computed over different pixel populations, and comparing them then measures the difference between two denominators rather than a property of the scene.

== Data Model and Streaming Computation <sec:streaming>

Each scene is a reflectance cube of shape $(n_"rows", n_"cols", n_"bands")$ with float32 values, an affine geotransform, a coordinate reference system, per-band centre wavelengths and a validity mask, and every stage is formulated so that its working memory depends on the spectral dimension $B = 300$ rather than on the pixel count $N$: the BIP layout stores each pixel spectrum contiguously, allowing efficient gathering of spectra at an arbitrary set of masked pixels, no-data pixels are propagated as NaN and excluded from every statistic, and block height is derived from a fixed byte budget (256 MiB) rather than a fixed row count, so the memory bound is a stated parameter rather than incidental.
Spectral algorithms are valid only on calibrated reflectance, so the workflow first classifies the input as raw, scaled or surface reflectance from its dynamic range, applying a per-band empirical-line-method gain and offset @smith1999elm where needed; the products used here are already reflectance, so the step is not exercised but is retained for less-processed inputs.

== Minimum Noise Fraction Transform <sec:mnf>

Principal component analysis (PCA) orders components by variance and is optimal only when the noise is spectrally white, whereas the MNF transform orders components by signal-to-noise ratio @green1988mnf.
The noise covariance $bold(Sigma)_n$ is estimated by the shift-difference method, which approximates the noise at a pixel by its difference from a neighbouring pixel,

$ bold(Sigma)_n = 1/(2 M) sum_(i in cal(P)) (bold(x)_i - bold(x)_(i'))(bold(x)_i - bold(x)_(i'))^top, $ <eq:noise>

where $cal(P)$ is the set of $M$ horizontally adjacent pixel pairs in which both members are valid, which excludes pairs straddling a no-data boundary, $bold(x)_i in RR^B$ is a pixel spectrum, and the factor $1\/2$ corrects for differencing two independent noisy observations.
The transform jointly diagonalises the data and noise covariances, which is the generalised eigenproblem

$ bold(Sigma)_x bold(v)_j = lambda_j bold(Sigma)_n bold(v)_j, quad j = 1, dots, B, $ <eq:mnf>

with $bold(Sigma)_x$ the data covariance and $(lambda_j, bold(v)_j)$ the eigenpairs ordered by decreasing $lambda_j$.
Both covariances are accumulated in the single streaming pass of @sec:streaming, after which @eq:mnf is a dense $B times B$ decomposition of negligible cost, and the MNF scores are the projection of the centred spectra onto the leading $k$ eigenvectors, $bold(Y) = (bold(X) - bold(mu)) bold(V)_k$.

Writing $bold(Sigma)_x = bold(Sigma)_s + bold(Sigma)_n$ with $bold(Sigma)_s$ the signal covariance, @eq:mnf gives $lambda_j = 1 + (bold(v)_j^top bold(Sigma)_s bold(v)_j) \/ (bold(v)_j^top bold(Sigma)_n bold(v)_j)$, so the signal-to-noise ratio of component $j$ is $lambda_j - 1$ and signal equals noise at $lambda_j = 2$ rather than at $lambda_j = 1$.
A retention floor of $lambda > 1.5$ keeps components whose signal power is half their noise power, which is a permissive choice made so that the endmember search is not starved of dimensions.
Because $bold(Sigma)_s$ is positive semi-definite, every $lambda_j$ should satisfy $lambda_j >= 1$, so any eigenvalue below unity means the noise estimate exceeds the data covariance in that direction, and the count of such eigenvalues is a direct diagnostic of noise overestimation, reported in @sec:dim.

== Radiometric Index Stack <sec:indices>

Alongside the MNF subspace we compute a stack of twelve radiometric indices, each targeting a distinct optical property of the shore surface (@tab:indices), as interpretable features complementing the statistically optimal but abstract MNF components.
Most take the normalised-difference form $"ND"(lambda_1, lambda_2) = (R(lambda_1) - R(lambda_2)) \/ (R(lambda_1) + R(lambda_2))$, where $R(lambda)$ is the reflectance at the band nearest $lambda$, and the brown-algae index (BAI) is defined here to exploit the fucoxanthin absorption that suppresses reflectance across 450–540 nm @smithalberte1994absorption.
Only NDVI enters a decision in this paper — as the stratifying variable of @sec:consensus, the vegetation scale of @sec:completeness and the model-free coverage reference of @sec:index-res — and the remaining indices are supporting features.

#figure(
  caption: [Radiometric index stack.
    Subscripts denote centre wavelengths in nm, and the band nearest each wavelength is used.
    #super[†] The floating-algae and modified water indices use NIR-only adaptations, with the long-wavelength anchor at 900 nm rather than in the short-wave infrared (SWIR): the Pika-L does not reach the SWIR, and the coefficient of variation of these scenes rises sharply past 900 nm (@sec:dim).
    BAI has no prior source and is defined here.
  ],
  table(
    columns: (auto, auto, 1fr),
    align: (left, left, left),
    [*Index*], [*Definition*], [*Target property*],
    [NDVI @rouse1974ndvi], [$(R_800 - R_670)\/(R_800 + R_670)$], [General photosynthetic cover],
    [NDRE @gitelson1994ndre], [$(R_750 - R_705)\/(R_750 + R_705)$], [Red-edge chlorophyll],
    [ChlRE @gitelson1994ndre], [$R_750 \/ R_705 - 1$], [Chlorophyll concentration],
    [GNDVI @gitelson1996gndvi], [$(R_750 - R_550)\/(R_750 + R_550)$], [Canopy chlorophyll],
    [EVI @huete2002evi], [$2.5(R_800 - R_670)\/(R_800 + 6 R_670 - 7.5 R_480 + 1)$], [Structure, glint-robust],
    [OSAVI @rondeaux1996osavi], [$1.16(R_800 - R_670)\/(R_800 + R_670 + 0.16)$], [Substrate-adjusted cover],
    [PRI @gamon1992pri], [$(R_531 - R_570)\/(R_531 + R_570)$], [Xanthophyll / light use],
    [BAI], [$(R_570 - R_520)\/(R_570 + R_520)$], [Brown-algae (fucoxanthin)],
    [MPRI @gitelson2002fraction], [$(R_550 - R_670)\/(R_550 + R_670)$], [Pigment contrast (green-red)],
    [FAI #super[†] @hu2009fai],
    [$R_860 - [R_645 + (R_900 - R_645) frac(860 - 645, 900 - 645)]$],
    [Floating / emergent algae],

    [MNDWI #super[†] @xu2006mndwi], [$(R_550 - R_900)\/(R_550 + R_900)$], [Open-water enhancement],
    [NDWI @mcfeeters1996ndwi], [$(R_560 - R_860)\/(R_560 + R_860)$], [Surface wetness],
  ),
) <tab:indices>

== Consensus Endmember Extraction and Recovery Frequency <sec:consensus>

Under the linear mixing model, VCA projects the data onto directions orthogonal to the endmembers already found, taking the pixel of extreme projection as the next endmember @nascimento2005vca, needing no training spectra and running in the low-dimensional MNF subspace.
We extract $p = 7$ endmembers on the evidence of @sec:order, which rests on the model order the scene supports rather than on the size of the reference library.

A single run describes only the pixels it was given, and where a class occupies a few per cent of the surface, whether its extreme pixels fall in a given draw is close to a matter of chance.
We therefore repeat the search over $R = 30$ replicates, each drawing half the surveyed pixels without replacement, and treat the ensemble as the estimate, so each replicate's search sees 3 009 620 pixels for Block B, a figure that matters for @sec:mechanism.
The scheme is half-sample subsampling rather than a bootstrap, and the construction is that of endmember bundles @bateson2000bundles @somers2011variability, with the difference lying in the quantity we read from it.

Each cluster yields a consensus endmember, taken as the mean of its members, together with a recovery frequency

$ f_j = 1/R sum_(r=1)^R bb(1)[ exists thin "a vertex of cluster" j "in replicate" r ], $ <eq:frequency>

where $bb(1)[dot]$ is the indicator function.
Clusters are ranked by $f_j$ and the leading $p$ are reported, with the fraction of the $R p$ vertices they account for stated so that the discarded remainder is visible.

The frequency of @eq:frequency is constrained by two properties: it is a proportion over $R = 30$ replicates, so it carries binomial uncertainty and we report a Wilson 95% interval with every value, and because the replicates are drawn without replacement from one fixed pixel population, any two share about half their pixels and are dependent, which makes that interval a lower bound rather than an exact coverage statement.

== Class Naming by Reference Matching <sec:naming>

VCA orders its vertices geometrically, so the index of an endmember carries no ecological meaning and class labels are assigned after extraction: each endmember is compared by spectral angle, a brightness-invariant measure of shape, against a library of seven literature reference spectra resampled to the sensor grid, with a one-to-one assignment solved as the linear assignment minimising the total matching angle.
The library is a naming aid rather than a validation reference: each entry is a 25-point curve spanning 400–1000 nm, digitised or reconstructed from published spectra — green and sediment after @hochberg2003benthic, seagrass after @fyfe2003seagrass, brown and red after @kutser2006seaweed and @smithalberte1994absorption, foam after @frouin1996foam, and water partly synthetic following @mobley1994light — with full provenance distributed alongside the code.

The assignment is a bijection, returning a class for every endmember however poor the fit, so we accept one only where the matching angle is at most 15°.
Furthermore, the spectral angle is dominated by whichever region carries the greatest magnitude; over the full VNIR range the library's four vegetation classes lie within 2.6° to 6.9° of one another, against 13.2° between green and brown and 7.0° for the closest pair when restricted to the pigment-diagnostic visible region (400–700 nm); and the 15° threshold is therefore wider than the spread of the classes it selects among, so an accepted match under the full-VNIR metric establishes that an endmember is vegetation-like or substrate-like but not which class within that group, a scope we state wherever a functional group is named.

== Sub-Pixel Abundance Estimation <sec:fcls>

Given the endmember matrix $bold(M) = [bold(m)_1, dots, bold(m)_p] in RR^(B times p)$, the abundance vector $bold(a)_i in RR^p$ of pixel $i$ minimises the reconstruction residual under the abundance non-negativity constraint (ANC) and the abundance sum-to-one constraint (ASC) @heinz2001fcls,

$
  hat(bold(a))_i = arg min_(bold(a)) norm(bold(x)_i - bold(M) bold(a))_2^2
  quad "s.t." quad a_j >= 0 forall j, quad sum_(j=1)^p a_j = 1,
$ <eq:fcls>

where $a_j$ is the fractional abundance of endmember $j$.
The two constraints make each $hat(a)_(i j)$ interpretable as the fraction of the pixel footprint attributable to endmember $j$, which is what the waterline requires since a 2 cm pixel there routinely mixes algae, water and sand.
The relative reconstruction residual $norm(bold(x)_i - bold(M) hat(bold(a))_i)_2 \/ norm(bold(x)_i)_2$ is retained for every pixel as a model-adequacy diagnostic requiring no reference data, and the result is an abundance cube $hat(bold(A)) in RR^(N times p)$. This solution is the exact active-set solution of @heinz2001fcls, verified to a mean absolute error of 0.005 against injected fractions on 100 000 synthetic mixtures.

== Endmember Completeness and Composition-Resolved Cover <sec:completeness>

Two key assumptions stand between an abundance cube and a physical cover figure; both fail on this survey.

=== The Endmember Set May Be Incomplete <sec:completeness-gap>

Geometric vertex search returns extreme *observed* pixels. If a material is present but never pure, no vertex represents it, causing the ASC of @eq:fcls to redistribute its abundance onto nearest recovered endmembers. The per-pixel residual of @sec:fcls identifies such unrepresented classes. We report its mean over the surveyed mask and the fraction of pixels exceeding a 0.5 residual threshold (reproducing $<50\%$ of signal norm).

Gaps indicated by high residual are closed by supplying absent endmembers directly from scene pixels rather than by increasing $p$, which splits existing surfaces (@sec:order). Here, open water is appended as the median spectrum of the darkest 0.1% pixels at 800 nm with NDVI $< 0.15$ (preventing shadowed vegetation with NDVI $> 0.4$ from being selected). Abundances are then re-solved against $bold(M)' = [bold(M), bold(m)_"water"]$, tracking residual and separability shifts.

=== Cover Follows From Composition, Not Footprint <sec:completeness-cover>

Maximum-abundance rules assume pure endmembers, overestimating cover when sub-pixel mixing occurs at 2 cm GSD. We instead compute total material cover by weighting mean endmember abundances $macron(a)_j = N^(-1) sum_i hat(a)_(i j)$ by their internal material fractions $c_(j m)$:

$
  phi.alt_m = sum_(j=1)^p c_(j m) thin macron(a)_j, quad A_m = phi.alt_m N (Delta x)^2, quad Delta x = 0.02 " m".
$ <eq:material>

Because $hat(bold(a))_i$ and the rows of $bold(C)$ lie on the simplex, $phi.alt_m$ forms a self-normalizing nested mixture. Composition $bold(C)$ is evaluated via two approaches:

1. *NDVI scaling*: Endmember NDVI ($V_j$) is mapped via standard two-endpoint linear scaling @gutman1998fractional @carlson1997ndvi:
$ c_(j, "veg") = "clip"((V_j - V_"sed") \/ (V_"veg" - V_"sed"), thin 0, thin 1), $ <eq:ndvi-scale>
with $V_"sed"$ and $V_"veg"$ the sand and vegetation basis endpoints. Applying @eq:ndvi-scale directly to pixels yields the model-free reference of @sec:index-res.

2. *Spectral decomposition*: Endmembers are unmixed via FCLS onto a three-material basis plus a photometric-shade axis @adams1986shade, then renormalized over physical materials.

Scene basis spectra are selected without reference libraries: vegetation (median of $>99.9$th NDVI percentile), water (darkest 0.1% NIR), and sand (median of modal brightness decile for NDVI $<0.1$, avoiding glint and shell hash).

== Tiered Reporting of Classes <sec:gate>

An unsupervised chain produces $p$ abundance maps whatever the scene contains, so the results need a stated basis for how much weight each carries: a class is *separable* when its minimum pairwise spectral angle to any other consensus endmember exceeds $theta_min = 10°$, so that its abundance map is not an arbitrary partition of one physical surface across indistinguishable vertices, and a class is *adequately modelled* when the median relative reconstruction residual over the pixels it is assigned does not exceed 0.5.
The second criterion is not redundant with the first, since separability and recovery frequency are both properties of the endmember *set* and neither asks whether the mixture model reproduces the pixels a class actually claims, which is the condition @sec:completeness-gap addresses.
A class is *established* when it is separable, adequately modelled and its recovery frequency exceeds $f_min = 0.8$, and one meeting the first two tests but recovered less often is *provisional*, while endmembers failing separability or model adequacy are aggregated into a single background group.

Suppressing a provisional class would discard a detection for being hard to find rather than wrong, while presenting it unqualified beside an established class would lend it the same authority; naming the tier does neither, and identifies which classes a further acquisition would confirm.
All thresholds used throughout (the MNF eigenvalue floor, endmember count, replicate count, cluster linkage angle, match acceptance angle, water-selection criteria, separability angle, residual and frequency cut-offs) are set by judgement rather than derived, and are exposed as command-line defaults in the released code.

== Hard Labelling <sec:hard>

A hard classification follows from the abundance cube by the maximum-abundance rule, $c_i = arg max_j hat(a)_(i j)$, with pixels whose dominant abundance falls below 0.5 left unclassified, refined by a morphological closing then opening with an 8-connected structuring element and the removal of connected components smaller than 25 pixels.
This map is reported for its spatial structure, while the cover fractions of @eq:material are computed from the abundances directly, for the reason given in @sec:completeness-cover.

== Synthetic Validation Design <sec:synth>

Because real acquisitions lack ground-truth abundances, performance is evaluated on realistic synthetic scenes. To avoid overly optimistic validation, the synthetic generator addresses three common pitfalls:

- *Spectra*: Endmembers are generated via smooth multiplicative perturbations of library spectra, scoring recovery against true injected vectors rather than ideal library targets.
- *Abundances*: Softmax-transformed, spatially correlated random fields restrict pure pixels to naturally homogeneous regions rather than imposing them scene-wide.
- *Noise and Prevalence*: Noise reflects Block B empirical covariance with an AR(1) column-wise gain walk. Vegetation classes are log-odds suppressed to a few percent cover to test detection of rare classes.

Validation comprises two statistical protocols:

1. *Extraction Ablation (@sec:ablation)*: A fully crossed design across 5 configurations, 5 SNRs, and 3 striping amplitudes with 10 repeats per cell (150 runs per configuration). It scores mean spectral angle (after optimal matching) and abundance RMSE for single vertex searches (compared to @sec:consensus).
2. *Stratification Test (@sec:strat)*: Evaluates full consensus search twice (blind vs. stratified) across 30 identical scene resamples. Paired-cell comparisons are evaluated via mean differences (95% CI), Wilcoxon signed-rank tests, and Holm-adjusted $p$-values.

== Implementation and Reproducibility <sec:impl>

The processing chain is implemented in Python, and timed on an AMD Ryzen 7 5800X (8 cores, 16 threads) with 32 GB RAM.
Every stage is a command-line script with an explicit random seed and the thresholds above as its defaults, and the extraction of @tab:angles was re-run from the archived cube and reproduced the table bit for bit.

= Results <sec:results>

Unless stated otherwise, the results below are those of Block B, taken as the representative scene, and Block A is reported in @sec:blockA.

== Noise Structure and Retained Dimensionality <sec:dim>

Mean reflectance rises from coastal-blue to a near-infrared plateau, with the per-band coefficient of variation lowest in green–red and rising sharply beyond 900 nm due to water absorption and lower sensor SNR. This motivates noise whitening and anchoring long-wavelength index baselines at 900 nm. Shift-difference noise exhibits matching spectral trends, and the resulting MNF eigenvalue spectrum (@fig:scree) is strongly concentrated ($lambda_1 = 960.1$).

Applying the $lambda > 1.5$ floor retains $k = 16$ components for Block B ($lambda_16 = 1.60$), capturing 80.1% of cumulative SNR. Retained components show clear spatial coherence (shoreline, wrack line, algal patches), with 13 satisfying $"SNR" = lambda - 1 > 1$ (@sec:mnf). Only 2 of 300 eigenvalues fall below unity ($lambda_300 = 0.982$), bounding shift-difference noise overestimation to at most 1.8% below the floor.

== Model Order <sec:order>

Two independent lines of evidence determine the endmember count $p$. First, the mean relative reconstruction residual over a 20 000-pixel sample drops from 0.66 at $p = 3$ to 0.49 at $p = 6$, beyond which it flattens (reading 0.51 at $p = 7$ and 0.50 at $p = 10$; @fig:scree, right). Because vertex searches are re-run per $p$ without nesting, residual fluctuations (~0.05) reflect sampling noise rather than true structural gains beyond $p = 6$.

#figure(
  grid(
    columns: (1fr, 1fr),
    column-gutter: 8pt,
    image("figures/fig02_scree.png", width: 100%), image("figures/fig04b_model_order.png", width: 100%),
  ),
  caption: [(*left*) MNF eigenvalue spectrum for Block B, with the $lambda = 1.5$ retention floor dashed.
    (*right*) Mean relative reconstruction residual against endmember count $p$, over a 20 000-pixel sample from a single blind extraction per $p$; the curve is non-monotonic because the vertex set is re-drawn at each $p$ and is not nested.
  ],
) <fig:scree>

Second, the consensus clustering stage saturates directly: requesting $p in {9, 10, 12, 16}$ endmembers yields only 7–8 distinct consensus clusters. Additional endmembers degrade separability, reducing the minimum pairwise spectral angle from 11.4° at $p = 7$ to 6.4° at $p = 8 text(--) 10$. Increasing $p$ thus splits existing surfaces rather than introducing true classes, which is why the open-water gap (@sec:water) is resolved by supplying a missing spectrum rather than increasing $p$. Consequently, we set $p = 7$, matching reference library cardinality while noting that subspace estimators like HySime or virtual dimensionality @bioucasdias2008hysime @changdu2004vd remain the principled approach for fixing $p$.

== Radiometric Index Stack and the Model-Free Coverage Reference <sec:index-res>

The full index stack of @tab:indices renders the principal surface types as spatially distinct fields: the red-edge indices and NDVI separate vegetated cover from sand and water, the brown-algae index responds over the Phaeophyceae patches, and MNDWI separates standing water from the uncovered substrate.
Only NDVI is carried into a decision, so it alone is shown in detail below.

NDVI is the most directly diagnostic of emergent macroalgae (@fig:ndvi): the near-infrared to red contrast of photosynthetic tissue is strong against the spectrally flat sand and the near-infrared-absorbing water, and thresholding at $"NDVI" >= 0.25$ isolates the emergent thalli as compact patches along the upper shore, covering 259 724 pixels, or 103.9 m#super[2] and 4.31% of the surveyed area.
Applying the two-endpoint relation of @eq:ndvi-scale to the same pixels, with the endpoints of @sec:completeness-cover ($V_"sed" = +0.052$, $V_"veg" = +0.906$), gives a sub-pixel estimate of 3.77%, or 90.9 m#super[2], and the two bracket the model-free answer, the threshold counting a whole pixel wherever vegetation dominates it and the sub-pixel form counting the fraction.

These estimates involve no geometry, no model order and no endmember set, and serve as the stratifying variable of @sec:consensus and as the reference against which the unmixed cover of @sec:cover-res is compared — though not an independent confirmation of it, since both are driven by the same near-infrared to red contrast in the same pixels.

#figure(
  image("figures/fig_ndvi_hero.png", width: 100%),
  caption: [NDVI isolates emergent macroalgae on the Block B shore.
    (*a*) True-colour orthomosaic, where the small blue rectangle near the centre is the reference reflectance panel deployed during the campaign.
    (*b*) NDVI, scaled from $-0.2$ to $0.8$, with photosynthetic cover appearing green against the low-NDVI sand and water.
    (*c*) Pixels with $"NDVI" >= 0.25$ highlighted on the true-colour base.
  ],
) <fig:ndvi>

== Extracted Endmembers, Recovery Frequency and Separability <sec:em-res>

A single VCA run on 198 015 pixels yields seven endmembers, including an _Ulva_-like green macroalga matching library reference within 9.0° (@fig:endmembers). However, single-run endmembers fail separability (@sec:gate) with a minimum pairwise angle of 2.3°, and exhibit sample-dependent instability—missing vegetation vertices entirely in 3 of 9 trial runs.

Consensus extraction across 30 replicates stabilizes endmembers, accounting for 207 of 210 vertices and raising minimum pairwise separability to 11.4° (@tab:angles). Only two endmembers are recovered consistently in all 30 replicates: sediment (matching reference to 2.3°) and a mixed vegetated class (20.9° from reference, reported by measured optics). The green macroalga matches at 9.0° but appears in only 5 of 30 replicates ($f = 0.17$), illustrating why frequency and separability must be reported together: green algae are highly separable (16.3°) yet rarely recovered, whereas mixed vegetation is consistently recovered ($f = 1.00$) but barely separable (11.4°). Wilson 95% intervals emphasize point-estimate uncertainty (e.g., bright substrate at $f = 0.73$, CI $[0.56, 0.86]$ straddling $f_min = 0.8$).

Two naming cautions apply (@sec:naming): full-VNIR matches confirm broad vegetation- or substrate-like spectral shapes rather than species-level taxa, and the endmember closest to water is assigned at 50.2° (reported as bright substrate), confirming the scarcity of pure open-water pixels (@sec:water).

#figure(
  image("figures/fig05_endmembers.png", width: 82%),
  caption: [Reflectance spectra of the seven consensus endmembers.
    Solid lines are endmembers whose library match falls within the 15° acceptance threshold, dashed lines are endmembers reported by their measured optics.
    Vertical guides mark the fucoxanthin trough (≈515 nm) and the red-edge inflection (≈700 nm).
  ],
) <fig:endmembers>

#figure(
  caption: [Evidence for each consensus endmember of Block B, over $R = 30$ replicates.
    _Match_ is the full-VNIR spectral angle to the assigned library reference and _supported_ whether it falls within the 15° acceptance threshold.
    _Recovered_ is the number of replicates containing a vertex of that cluster, _frequency_ that number over $R$, and the interval is a Wilson 95% binomial interval, which is a lower bound on the uncertainty because the replicates share pixels (@sec:consensus).
    _Nearest_ is the minimum pairwise angle to any other consensus endmember, and all seven exceed $theta_min = 10°$.
    An accepted match indicates a vegetation-like or substrate-like shape, not a group-level identification (@sec:naming).
  ],
  table(
    columns: (auto, auto, auto, auto, auto, auto, auto),
    align: (left, right, center, right, center, right, left),
    [*Reported as*], [*Match (°)*], [*Supported*], [*Recovered*], [*Frequency [95% CI]*], [*Nearest (°)*], [*Tier*],
    [green algae], [9.0], [yes], [5/30], [0.17 [0.07, 0.34]], [16.3], [provisional],
    [mixed vegetated 1], [18.4], [no], [2/30], [0.07 [0.02, 0.21]], [15.9], [provisional],
    [mixed vegetated 2], [20.9], [no], [30/30], [1.00 [0.89, 1.00]], [11.4], [*established*],
    [mixed vegetated 3], [30.5], [no], [2/30], [0.07 [0.02, 0.21]], [11.4], [provisional],
    [sediment], [2.3], [yes], [30/30], [1.00 [0.89, 1.00]], [11.7], [*established*],
    [bright substrate], [50.2], [no], [22/30], [0.73 [0.56, 0.86]], [12.2], [provisional],
    [foam], [9.1], [yes], [17/30], [0.57 [0.39, 0.73]], [12.2], [provisional],
  ),
) <tab:angles>

== An Incomplete Endmember Set, and Its Repair <sec:water>

Although the endmember set of @tab:angles passes separability and recovery tests, it misdescribes a large portion of the scene, as predicted by @sec:completeness-gap. Two classes labeled as vegetated—_mixed vegetated 2_ (NDVI 0.345) and _mixed vegetated 3_ (NDVI 0.364)—are assigned to pixels with median NDVI near 0.10 and positive MNDWI ($+0.03$). Representing standing water and dark wet sand, these classes erroneously account for 30.0% of total abundance.

Because pure open-water pixels are scarce on the uncovered shore, vertex searches ($p = 7 text(--) 16$) fail to isolate a water endmember (all NIR reflectances $>= 0.14$). Consequently, the ASC redistributes water pixels onto the darkest available endmembers. The per-pixel residual detects this unspanned surface without reference data: mean relative residual is 0.264, with 7.40% of pixels exceeding 0.5 along a coherent seaward band (@fig:closure, left).

Appending an open-water spectrum (NDVI $-0.020$, 800 nm reflectance 0.053 from 5633 dark NIR pixels; @sec:completeness-gap) repairs the set. Re-unmixing against $bold(M)'$ reduces mean residual to 0.191 and cuts the unreconstructed fraction hundredfold from 7.40% to 0.07% (@tab:closure). Water captures 18.6% total abundance, reducing _mixed vegetated 2_ and _3_ to 0.8% and 4.0%, respectively, while maintaining a 11.4° minimum separability margin (water sits 35.3° from its nearest neighbor). This demonstrates why model adequacy (@sec:gate) is vital alongside separability and reproducibility.

#figure(
  caption: [Effect of supplying the absent water endmember on Block B.
    _Residual > 0.5_ is the fraction of surveyed pixels for which the mixture model reproduces less than half the signal norm.
    _Minimum angle_ is the smallest pairwise spectral angle in the endmember set, against $theta_min = 10°$.
    The post-repair per-endmember abundances are given in @tab:areas.
  ],
  table(
    columns: (1.3fr, auto, auto),
    align: (left, right, right),
    [*Quantity*], [$bold(M)$, $p = 7$], [$bold(M)'$, $p = 8$],
    [Mean relative residual], [0.264], [*0.191*],
    [Residual > 0.5 (% of surveyed)], [7.40], [*0.07*],
    [Minimum pairwise angle (°)], [11.4], [11.4],
  ),
) <tab:closure>

#figure(
  image("figures/fig16_residual_closure_Zona_Captura_27-44_mosaic.png", width: 100%),
  caption: [Model adequacy before and after the endmember set is completed.
    Left and centre: per-pixel relative reconstruction residual on a common scale, without and with a water endmember.
    The coherent band of high residual along the seaward margin is what identifies the gap, and it is absent once the endmember is supplied.
    Right: the residual distribution for both sets, with the 0.5 adequacy threshold dotted.
  ],
) <fig:closure>

== Cover, and Its Reconciliation With the Model-Free Reference <sec:cover-res>

Even with a complete endmember set, converting abundance into material cover heavily impacts reported areas (@tab:reconcile). Conventional hard-labeling (14.3%) and raw abundance summing (31.5%) of the original set overstate vegetated cover threefold to sevenfold relative to model-free NDVI thresholding (4.31%). Completing the endmember set lowers the abundance sum to 8.37%, and applying composition weighting (@eq:material) closes the remaining gap—yielding 4.86% cover under NDVI scaling (@eq:ndvi-scale) and 6.96% under spectral decomposition, against model-free sub-pixel reference (3.77%).

The 4.86% NDVI-scaled cover aligns closely with the model-free reference, properly exceeding hard thresholding due to sub-pixel detection. Notably, the spread between composition conventions (4.86% vs. 6.96%) is driven primarily by the sediment endmember (69.8% scene cover; 1.9% NDVI vegetation content vs. 4.8% spectral decomposition content), demonstrating that rare-class cover accuracy is bounded by abundant-class purity rather than rare-class endmembers.

#figure(
  caption: [Vegetated cover on Block B by every estimator applied in this paper, all on the identical surveyed mask of 6 019 241 pixels (2408 m#super[2]).
    _Hard-label area_ counts the pixels the gate-passing vegetated classes win under the maximum-abundance rule after morphological refinement, which is what such a chain conventionally reports; _abundance sum_ sums $macron(a)_j$ over every endmember the descriptor rule names as vegetated; _composition-resolved_ applies @eq:material, on the NDVI scale of @eq:ndvi-scale or by spectral decomposition against the same basis.
    The SAM baseline of @sec:sam-baseline is included for comparison.
  ],
  table(
    columns: (1.75fr, auto, auto),
    align: (left, right, right),
    [*Estimator*], [*Cover (%)*], [*Area (m#super[2])*],
    [NDVI ≥ 0.25, model-free], [4.31], [103.9],
    [NDVI two-endpoint sub-pixel, model-free], [3.77], [90.9],
    [SAM to nearest library reference], [1.38], [33.2],
    [$bold(M)$, $p = 7$: hard-label area, gate-passing], [14.27], [343.6],
    [$bold(M)$, $p = 7$: abundance sum], [31.52], [758.9],
    [$bold(M)$, $p = 7$: composition-resolved, NDVI scale], [12.67], [305.1],
    [$bold(M)'$, $p = 8$: abundance sum], [8.37], [201.5],
    [$bold(M)'$, $p = 8$: composition-resolved, spectral], [6.96], [167.6],
    [$bold(M)'$, $p = 8$: composition-resolved, NDVI scale], [*4.86*], [*117.0*],
  ),
) <tab:reconcile>

Applying the maximum-abundance rule to the completed set $bold(M)'$ (@sec:hard, @tab:areas) correctly classifies the seaward band as standing water (18.6%) and sediment as dominant (69.8%). Total composition-resolved vegetated cover is 4.86%, with green macroalgae contributing 1.37 percentage points and the established mixed-vegetated class contributing 0.28 points (from 0.83% abundance at 34% vegetation content), replacing the uncorrected 14.3% hard-label claim.

#figure(
  caption: [Composition-resolved cover for Block B from the completed endmember set, with the evidence for each class.
    Percentages are of the surveyed area.
    _Abundance_ is the mean fractional abundance of the endmember, _veg. content_ its vegetation fraction on the NDVI scale of @eq:ndvi-scale, and _veg. cover_ their product, the contribution of that endmember to vegetated cover by @eq:material.
    _Frequency_ is the recovery frequency of @tab:angles; the supplied water endmember has none, since it does not come from the vertex search.
  ],
  table(
    columns: (1.4fr, auto, auto, auto, auto, auto, auto),
    align: (left, right, right, right, right, right, left),
    [*Class*], [*Abundance (%)*], [*Veg. content*], [*Veg. cover (%)*], [*Area (m#super[2])*], [*Frequency*], [*Tier*],
    [Green algae], [1.77], [0.77], [1.37], [33.0], [0.17], [provisional],
    [Mixed vegetated 1], [1.79], [0.25], [0.45], [10.8], [0.07], [provisional],
    [Mixed vegetated 2], [0.83], [0.34], [0.28], [6.8], [1.00], [*established*],
    [Mixed vegetated 3], [3.98], [0.37], [1.45], [34.9], [0.07], [provisional],
    [Sediment], [69.80], [0.02], [1.30], [31.4], [1.00], [*established*],
    [Bright substrate], [2.16], [0.00], [0.00], [0.0], [0.73], [provisional],
    [Foam], [1.03], [0.00], [0.00], [0.0], [0.57], [provisional],
    [Standing water], [18.64], [0.00], [0.00], [0.0], [--], [supplied],
    [*Vegetated total*], [--], [--], [*4.86*], [*117.0*], [--], [--],
  ),
) <tab:areas>

== Synthetic Validation of the Extraction Chain <sec:ablation>

Five configurations were compared on the synthetic scenes of @sec:synth: no transform, a variance-ordered PCA subspace, the MNF subspace with raw vertex-pixel endmembers, the MNF subspace with MNF-reconstructed endmembers, and the index-stratified search.
Absolute recovery errors are large in every arm (22.9° to 25.0° on average, since the library references sit within a few degrees of one another (@sec:naming) and four of the seven classes cover only a few per cent of the surface), but reconstructing endmembers from the retained MNF components lowers recovery error against no transform (1.55°, Holm $p < 10^(-4)$) and raw MNF (2.06°, Holm $p < 10^(-5)$), while stratification adds nothing further.
On abundance accuracy the ordering reverses, no transform giving the lowest RMSE and the stratified arm the worst (Holm $p < 10^(-5)$), so the synthetic validation supports the MNF stage on endmember recovery and not on abundance estimation — an RMSE of 0.35 on fractions bounded in $[0, 1]$ is obtained under conditions favouring the estimator, which is why the cover fractions of @sec:cover-res carry a stated spread rather than being presented as measurements — and striping amplitude does not separate the arms at any level tested, so the benefit of the MNF stage lies in noise whitening rather than in striping suppression.

The same runs calibrate the separability threshold: single-run endmembers have a mean minimum pairwise angle of only 1.5° to 1.7° even where all seven classes genuinely exist, against $theta_min = 10°$ and the 11.4° of the Block B consensus endmembers (@sec:em-res), so for single-run extraction the gate is conservative, discarding real structure rather than admitting false structure.

== Effect of Index Stratification <sec:strat>

Because stratification guarantees the vegetated stratum is searched, a high recovery frequency on a vegetated endmember cannot on its own be read as evidence about the scene (@sec:consensus), so we tested what it delivers.
On 30 synthetic scenes, blind and stratified searches from identical resamples each recovered the injected green-algae class in 5 of 30 scenes (Hodges–Lehmann shift 0.00, Wilcoxon $p = 0.20$): stratification does not make the rare class more findable, but where the blind search found it, it did so in a mean of 5% of replicates against 69% for the stratified search, redirecting rather than strengthening the search.
On Block B the effect on findability is equally weak (5 of 30 replicates stratified against 3 of 30 blind), but the effect on the endmember set as a whole is much larger: the blind search collapses to a single substrate cluster absorbing 176 of 210 recovered vertices, the minimum pairwise angle falling to 5.0° so no class passes the separability gate, whereas stratification raises that minimum to 11.4°, lifts the accepted library matches from 2 to 3, and raises even the sediment endmember's recovery frequency from 0.37 to 1.00 — a model-free index therefore does not make a rare class findable, but stops one surface consuming the entire vertex budget, at a cost in abundance accuracy.

== The Second Block <sec:blockA>

Block A was processed by the identical pipeline over the exact same shore coordinates, captured earlier in the low-tide window prior to Block B (@fig:block_comparison). The model-free index fraction reproduces closely (retained subspace $k = 14$ vs. $k = 16$; NDVI-positive cover 4.37% vs. 4.31%). Because Block A was flown at peak low tide before water began encroaching, its mixture model is adequate as extracted (mean residual 0.180, 0.23% above 0.5). The rising tide during the subsequent Block B acquisition introduced coastal water along the seaward margin, creating the open-water completeness gap identified in @sec:water.

The unsupervised class structure reproduces only in part: Block A returns credible vegetation matches (8.6° green, 12.4° brown) and a fully recovered sediment endmember ($f = 1.00$). However, no class passes all three criteria of the reporting gate (@sec:gate)—separability, model adequacy, and recovery frequency are each violated by different endmembers. Thus, while both blocks agree on index-derived vegetation cover and spectral shapes, the tidal progression and fine-scale spectral distinctness dictate what each block can formally report.

#figure(
  image("figures/fig18_block_comparison.png", width: 100%),
  caption: [Spectral and spatial comparison between Block A and Block B on the identical shore.
    (*a–c*) Block A, captured earlier at peak low tide: RGB orthomosaic, red-edge false colour, and NDVI field (4.37% cover). The shore is fully uncovered without standing water, yielding a low reconstruction residual (0.180), though no class satisfies all reporting gate criteria (@sec:gate).
    (*d–f*) Block B, captured immediately after as the tide was rising: coastal water encroaches on the seaward margin, triggering the open-water completeness gap (@sec:water). Post-repair, two classes reach the established tier, supporting a composition-resolved cover report (4.86%).
  ],
) <fig:block_comparison>


= Discussion <sec:discussion>

== Why the Search Misses a Rare Class <sec:mechanism>

Instability in endmember extraction (@sec:em-res) stems from vertex budget limits rather than sampling noise. With each replicate drawing 3 009 620 pixels (~130 000 vegetated pixels at 4.3% cover), sampling variability cannot explain missing rare classes. Instead, two dominant surfaces (sediment and mixed vegetation) absorb 154 of 210 available vertices across 30 replicates (@tab:angles), consuming 5 of 7 vertices before rare classes are reached.

Restricting analysis extent confirms this mechanism: partitioning mosaics into 640-pixel tiles (164 m#super[2]) elevates the vegetated endmember to the established tier in 5 of 12 Block B tiles and 4 of 8 Block A tiles (compared to zero over full Block A; @sec:blockA). Model order $p$ and spatial extent—not resampling count—are the true controls. Data-driven estimators for $p$ @bioucasdias2008hysime @changdu2004vd or spatial partitioning improve rare-class extraction far more than additional replicates.

The three workflow diagnostics operate independently: recovery frequency tests reproducibility, separability ensures spectral distinction (@sec:blockA), and model adequacy uniquely detects missing endmembers to enable repair (@sec:water). Two fundamental limits remain: functional groups cannot be assigned unambiguously due to tight library inter-class angles (2.6°–6.9° vs. 15° threshold; @sec:naming), and cover precision remains bounded by abundant-class purity (@tab:reconcile). Low recovery frequency physically reflects the sparse 4% early-season macroalgal cover, which summer peak acquisitions should resolve.

== An External Baseline <sec:sam-baseline>

As a check outside the chain itself, a direct Spectral Angle Mapper classifier @kruse1993sam with no endmember extraction, consensus or sub-pixel mixing assigns every surveyed Block B pixel to its closest of the seven library references under the same 15° threshold: sediment claims 85.4% of the area and the four vegetation classes 1.38% combined, with 12.3% of pixels beyond 15° of every reference — a far higher rejection rate than the consensus endmembers see, since individual pixel spectra carry the full sensor noise that cluster means average away.
This gives three estimates of emergent vegetated cover on the same mask — 4.31% model-free, 1.38% from SAM, 4.86% from the corrected consensus product — with SAM undershooting and the uncorrected unmixing overshooting, consistent with a hard classifier resolving a mixed pixel to whichever pure reference it leans closest to, disproportionately the more abundant substrate.

== Relation to Prior Work <sec:prior>

The construction used here is that of endmember bundles @bateson2000bundles @somers2011variability, run the extractor over many subsets and cluster the results, but that literature reads the spread within a bundle as a model of endmember variability and feeds it to a tolerant unmixing stage such as MESMA @roberts1998mesma, whereas we read how often a cluster appears across replicates and use it to decide what is reported rather than how it is unmixed — the closest analogue outside remote sensing is stability selection @meinshausen2010stability, admitting a variable only when selected across a large fraction of subsamples.
The completeness problem of @sec:completeness connects reading cover from endmember composition to the fractional-cover convention @gutman1998fractional @carlson1997ndvi transposed from indices to unmixing, and its photometric-shade axis to standard practice in spectral mixture analysis @adams1986shade; what the residual adds is a way to detect that the endmember set is incomplete before either is applied, from a quantity the abundance solve already produces.

Supervised hyperspectral classification of intertidal seaweeds reaches overall accuracies of 88% to 95% for dominant species @rossiter2020uav @diruit2024comparison @douay2022hyperspectral, but depends on field-measured or photo-interpreted training spectra and assigns one class per pixel with no stated confidence, so the present workflow trades species-level supervision for label-free deployability and explicit per-class evidence rather than a head-to-head accuracy figure; where reference data become available, the consensus endmembers can seed a matched-filter or SAM classifier @kruse1993sam, with recovery frequency serving as a prior on which classes are worth the supervision.

= Conclusions <sec:conclusions>

This paper presents an unsupervised sub-pixel workflow for centimetre-scale cover mapping from UAV hyperspectral imagery, coupling an MNF transform, a consensus vertex search, an exact FCLS abundance solve and a three-part reporting gate, and uses it to establish what such a workflow is entitled to report.

A single run of an unsupervised extractor does not support the class list it produces: over 30 consensus replicates the endmember matching a green-macroalgal reference to 9.0° is recovered in 5, while the endmember recovered in all 30 matches no reference within the acceptance threshold.
Reporting a recovery frequency alongside each endmember exposes this at the cost of one resampling loop and applies to any geometric extractor, but reproducibility and separability are not sufficient on their own, since neither asks whether the mixture model reproduces the pixels a class claims.
On Block B two separable classes, one recovered in every replicate, were shown instead to map standing water and wet sand: a vertex search cannot return a class whose pure pixels are absent, and the sum-to-one constraint redistributes it onto the darkest endmembers available, which retained positive NDVI and were named as vegetation.
The reconstruction residual identifies this at no cost, and the condition is correctable rather than only reportable: supplying the absent endmember from the scene's own darkest near-infrared pixels lowers the mean residual from 0.264 to 0.191 and the unreconstructed fraction from 7.4% to 0.07%, resolving standing water as a class covering 18.6% of the surveyed area while leaving the separability margin unchanged.

Cover must then be read from endmember composition rather than footprint: the hard-label area of the gate-passing vegetated classes puts vegetated cover at 14.3% of the Block B surveyed area against 4.31% from a model-free NDVI threshold, and completing the endmember set and weighting each endmember's abundance by its own vegetation content brings this to 4.86%, about one percentage point above the model-free estimate, in the direction a sub-pixel method should differ from a hard-thresholded one.
The spread across composition conventions, 4.86% to 6.96%, is set by the purity of the abundant class rather than the rare one, which is what limits how precisely an unsupervised chain can state a rare-class cover fraction.

Two further results qualify how the workflow should be used: the mechanism behind missed classes is vertex budget rather than sampling, since two surfaces consume five of the seven available vertices in a typical replicate, so model order and analysis extent are the levers that matter; and index stratification does not make a rare class findable but stops one surface consuming the whole vertex budget, which is what makes the recovered set separable at all.
Applied to the two blocks, the workflow reports sediment and standing water as the dominant surfaces of Block B with a mixed vegetated class established and four provisional, while on Block A no class satisfies both separability and frequency and no cover is reported: naming which classes are provisional, and which do not survive the gate, is what turns a single low-tide survey into a specification for the next one.

Future work will replace the endmember count with a data-driven subspace estimate @bioucasdias2008hysime @changdu2004vd, extend the completeness test to an automated search over candidate absent endmembers, replace the literature library with field-measured reference spectra, and extend acquisition across the tidal and seasonal cycle.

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

  *Acknowledgments:* The authors thank the atlanTTic Research Center of the Universidade de Vigo and ANFACO-CECOPESCA for the orthomosaic processing.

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
    [ANC], [Abundance Non-negativity Constraint], [MNF], [Minimum Noise Fraction],
    [ASC], [Abundance Sum-to-one Constraint], [NDVI], [Normalised Difference Vegetation Index],
    [BAI], [Brown-Algae Index], [NDRE], [Normalised Difference Red-Edge index],
    [BIP], [Band-Interleaved-by-Pixel], [NIR], [Near-Infrared],
    [DN], [Digital Number], [PCA], [Principal Component Analysis],
    [ELM], [Empirical Line Method], [RMSE], [Root-Mean-Square Error],
    [FCLS], [Fully Constrained Least Squares], [RTK], [Real-Time Kinematic],
    [GSD], [Ground Sampling Distance], [SAD], [Spectral Angle Distance],
    [MESMA], [Multiple Endmember Spectral Mixture Analysis], [SAM], [Spectral Angle Mapper],
    [MNDWI], [Modified Normalised Difference Water Index], [SNR], [Signal-to-Noise Ratio],
    [SWIR], [Short-Wave Infrared], [UAV], [Unmanned Aerial Vehicle],
    [VCA], [Vertex Component Analysis], [VNIR], [Visible and Near-Infrared],
  )
]

#set heading(numbering: none)
#bibliography("references.bib", title: "References", style: "mdpi.csl")
