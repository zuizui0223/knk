# NEON equal-effort spatial aggregation — verified results 2026-11-29

New observational source lane from parent PR27 c45911232c6f080e694e08f67553e595a6fc8566. Author-derived NEON DP1.10058.001 species-rank 1m² cover archive at genophenoenvo/neon-datasets commit 1831bbfa8bf51724fd626728af43e88dba176946. Source gate run 46272955288 SUCCESS; artifact 15315500075 SHA256 d883eb2acab4a1a6f5d1265418b9b57d051941a3e38af17062062cf39a672d85. Pinned CSV Git blob 33c5dcc8090c0300ec36213fccdfdcd90b5bbdab SHA256 e04de03425d8a44e6f4231bdf98d70e4bcaeee1410b96e77983f9ed7ff5e66b7. Curation script checked. 293078 unique uid rows, 3035 recorded taxon names, 1307 physical plots, 39 sites. 42785 observed subplot/date events; 1105 excluded for duplicate named taxa or invalid cover (3873 duplicate species-event rows, 814 invalid cover rows; overlaps allowed). All coordinates stable in this derived file, not independently validated survey accuracy. One season-matched three-year same-subplot trajectory per physical plot, one window per site selected using only eligibility. 28 eligible sites and 743 candidate plots, all used over draws. Source recorded taxa only, not official full census roster; omitted recorded taxa within observed eligible events set to zero analytically, not proven absences. No missing entire visits imputed.

Prescore 4e4f3f6b3d346247d2ef5f6da32ca899446ee524. Run 46273400315 SUCCESS at f873baf43ae74a6df7bdd2d6369b76e7c8f5ab51, job 141379129960, artifact 15314793518 SHA256 60b04808ac37c4dfaaa6c9a3dd6a29f9135fb609869ad0fe745e2a873feb831b. Exact source and selected window replay. 128 fixed draws per site, 3584 dependent draws total; six disjoint training plots and six held plots in each draw. Enumerate all 15 matchings of the same six held plots into three groups of two. Near/far = minimum/maximum total distance matching. All held plots appear once in each geometry. Site equal weighting; no p-value or independent draw inference.

## Observed spatial structure
R = uncentered pair cross-product of annual cover-change vectors normalized by singleton change energy, within-site ratio of draw means. R is not Pearson correlation. Equal-site means:
| Comparison | Near | Far | Near−far | Sites near>far |
|---|---:|---:|---:|---:|
| Target co-change R | .056988 | .016506 | .040482 | 21/28 |
| Previous co-change R | .044490 | .023335 | .021155 | 17/28 |
| First-year Bray–Curtis | .827716 | .857059 | −.029343 | 6/28 |
| Second-year Bray–Curtis | .835344 | .862401 | −.027057 | 2/28 |
| Distance (m) | 2161.216 | 4797.058 | −2635.842 | 0/28 |
| Mean calendar-day gap | 11.588790 | 14.554812 | −2.966022 | 0/28 |

Season sensitivity requires each pair within 30 calendar days in each of three years, >=32 eligible draws per site: all 28 sites, 2991 dependent draws. Target R near .065792 vs far .028138, difference .037653; 21/28 positive. Previous R difference .016694, 18/28 positive. Near/far distances 2249/4182m; residual calendar gap 7.16/8.92 days. This reduces but does not eliminate phenological confounding. Composition similarity, habitat, shared species response, detectability and measurement timing not separated; no causal spatial effect or direct interaction evidence. Positive co-change indicates less cancellation of signed changes under near grouping, not necessarily higher predictability or larger population response.

## Forecast transfer
Prediction uses only prior annual changes at training plots; held plots and future outcomes not used for parameter fitting. Composition3 selects by first-year composition; near3/far3/random3 each three training plots; site6 different information count. Pair predictions averaged over the same held plots. Loss = squared vector error across recorded species, normalized by site singleton target-change energy. Equal-site means:
| Model | Near pairs | Far pairs |
|---|---:|---:|
| zero | .528494 | .508253 |
| random3 | 1.371690 | 1.351449 |
| near3 | 1.200287 | 1.066206 |
| far3 | 1.382844 | 1.262887 |
| composition3 | 1.075489 | 1.046297 |
| site6 | 1.009044 | .988803 |

All five nonzero forecasts worse than no-change in ALL 28 sites for near and far, including season sensitivity. Conditional on choosing an uncalibrated prior-change forecast, composition3 improves over equal-count random3 in 27/28 sites for both geometries; near3 20/28 near and 28/28 far (season sensitivity 22/28 and 27/28). These are relative improvements among inferior forecasts, not absolute forecasting skill. No-change remains controlling benchmark; no model tuning. Site6 uses twice as many prior plots and cannot establish same-information superiority. Near3 gain over random3 is smaller in near than far geometry at 27/28 sites; this counterintuitive result is consistent with geographically correlated prediction errors, not evidence of lower actual local interaction predictability.

Exact paired squared-vector loss identity E_pair=.5(singleton mean squared residual norm + mean pair residual dot product) holds for every fold/model/matching, max relative numerical residual 2.284e-15. Thus geometry-specific loss differences arise from residual cross-products with the same marginal singleton errors; random3, site6 and zero have common per-plot prediction within draw, so differences in gains vs zero cancel exactly across matchings. Variable prediction (near3/far3/composition3) changes cross-products. This is an actual geographic grouping contrast at equal effort, not proof of geographic emergence or causal interaction. Next test separate spatial similarity of response magnitudes (absolute dot product) from signed response agreement, with matched pre-existing composition/date conditions, and genuinely forward calibrated forecasts with additional years. Do not promote negative raw forecasts to positive result.

Receipts validation/ahif_v1/neon_spatial_source_gate_20261129.json and neon_spatial_aggregation_summary_20261129.json. 1008 dependent site×lane×geometry×model rows registered in database/ahif_mechanism_v0/neon_spatial_site_effects_20261129.csv, no meta eligibility. One new observational source family, not 28 independent manipulation experiments; no SQLite v0.8 update, signed coefficients, formal meta-analysis, or manuscript changes.
