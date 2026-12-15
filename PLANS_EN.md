# English summary of the six plans

The Turkish files are the sealed originals. This summary was written afterwards, for readers, on 15 December 2026.

## 1. Scan of 41 pairs (`HIPOTEZ_onkayit.md`)

Question: which relations between nutrient biomarkers and common laboratory values have a shape that a linear model misses? Seven biomarkers (vitamin C, 25-hydroxyvitamin D, folate, vitamin B12, beta-carotene, retinol, alpha-tocopherol) and six outcomes (uric acid, CRP, ALT, HbA1c, eGFR, hemoglobin), without vitamin B12 and CRP. Discovery in 2003–2006, replication in later cycles. Weighted regression with a five-knot spline; adjusted Wald test of the nonlinear terms; false discovery rate below 0.05; classes linear, U, inverted U, threshold or plateau, and monotone curve; replication with Holm correction and the same class. Controls: vitamin C and uric acid, ferritin and hemoglobin.

## 2. Inflammation (`HIPOTEZ_retinol_hb_onkayit.md`)

Question: does inflammation explain the threshold between retinol and hemoglobin? Models M0, M1 (with CRP, primary), M2, S1 and S2 as in the manuscript. Transferrin saturation is added for description only. A threshold is retained if nonlinearity p < 0.05, the class is threshold with a positive lower arm, and attenuation is below 50%. Primary decision: M1 in 2003–2006 and 2017–2018. First look at 1999–2002 as an independent set. Conditions for reporting the finding are fixed in advance.

## 3. Supplements, subgroups and NHANES III (`HIPOTEZ_retinol_hb_ek_onkayit.md`)

Questions: does supplement use explain the threshold, is it limited to one subgroup, and is it present in NHANES III? M1 with any supplement use (primary), with supplements containing vitamin A, and in non-users; M1 in men, women, ages 20–49 and 50 or older, with tests of heterogeneity; M1 in NHANES III with CRP in three categories. Conditions under which the finding would be dropped are fixed in advance.

## 4. Wide scan (`HIPOTEZ_genis_onkayit.md`)

The same question for all ordered pairs of 64 laboratory and examination variables in the ten cycles from 1999 to 2018. Discovery and replication in alternate cycles; breakpoint found in discovery and fixed in replication; Holm correction; a calibration with permuted residuals; a check for changes of laboratory method; five positive controls. If two of the first three controls fail, the scan is reported as not sensitive enough.

## 5. Red cell distribution width (`HIPOTEZ_retinol_rdw_onkayit.md`)

Written after the wide scan had found a threshold between retinol and RDW. Question: do inflammation or iron status explain it, and is it present in NHANES III, where this relation had not been examined? Models as in plan 2, plus M1 with transferrin saturation as a spline and M1 among participants without anemia. Conditions for including the result in the manuscript are fixed in advance.

## 6. Iron status, albumin and illness combined (`DEMIR_HASTALIK_plan.md`)

A robustness check, written when all other results were known. Question: does the lower arm disappear when iron status, albumin and illness enter the model together, and is it present in healthy adults with adequate iron stores? Combined estimate from 2017–2018, 1999–2002 and NHANES III. Decision: "remains" if the lower confidence limit is above zero and attenuation is below 50%; "partly explained" if only one of the two holds; "explained" if neither holds. For each outcome the plan states in advance how the manuscript would change. Limits accepted in advance: iron status may lie on the causal path, so the full model may adjust too much.
