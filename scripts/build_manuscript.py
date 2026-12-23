# -*- coding: utf-8 -*-
"""Build the BIB Problem Solving Protocol manuscript, supplementary tables and table file.

Outputs go to <root>/manuscript/; inputs are read from <root>/tables/.
Set PLATE_ID_ROOT to override the repository root."""
import os, re, csv
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.environ.get('PLATE_ID_ROOT', HERE)
OUTDIR = os.path.join(ROOT, 'manuscript')
os.makedirs(OUTDIR, exist_ok=True)
OUT_MAIN = os.path.join(OUTDIR, '01_Manuscript_BIB_PSP.docx')
OUT_SUPP = os.path.join(OUTDIR, '02_Supplementary_Tables_S1-S4.docx')
OUT_TABLES = os.path.join(OUTDIR, '06_Tables_BIB_PSP.docx')
FONT = 'Times New Roman'


def setup(doc):
    s = doc.sections[0]
    s.page_height, s.page_width = Cm(29.7), Cm(21.0)
    s.top_margin = s.bottom_margin = s.left_margin = s.right_margin = Cm(2.5)
    st = doc.styles['Normal']
    st.font.name = FONT
    st.font.size = Pt(12)
    st.element.rPr.rFonts.set(qn('w:eastAsia'), '宋体')
    pf = st.paragraph_format
    pf.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE
    pf.space_before, pf.space_after = Pt(0), Pt(6)


def para(doc, text, bold=False, size=12, after=6, before=0):
    p = doc.add_paragraph()
    r = p.add_run(text)
    r.bold, r.font.size, r.font.name = bold, Pt(size), FONT
    p.paragraph_format.space_after = Pt(after)
    p.paragraph_format.space_before = Pt(before)
    return p


def three_line(table):
    for row in table.rows:
        for cell in row.cells:
            tcPr = cell._tc.get_or_add_tcPr()
            for el in tcPr.findall(qn('w:tcBorders')):
                tcPr.remove(el)
            bd = OxmlElement('w:tcBorders')
            for edge in ('top', 'left', 'bottom', 'right'):
                e = OxmlElement('w:' + edge)
                e.set(qn('w:val'), 'nil')
                bd.append(e)
            tcPr.append(bd)


def add_rule(table, row, edge, sz):
    for cell in row.cells:
        tcPr = cell._tc.get_or_add_tcPr()
        bd = tcPr.find(qn('w:tcBorders'))
        e = OxmlElement('w:' + edge)
        e.set(qn('w:val'), 'single')
        e.set(qn('w:sz'), str(sz))
        bd.append(e)


def add_table(doc, rows, caption=None, note=None, fs=9):
    if caption:
        para(doc, caption, bold=True, size=10, after=4, before=10)
    tb = doc.add_table(rows=len(rows), cols=len(rows[0]))
    tb.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, row in enumerate(rows):
        for j, v in enumerate(row):
            c = tb.cell(i, j)
            c.text = ''
            r = c.paragraphs[0].add_run(str(v))
            r.font.size, r.font.name, r.bold = Pt(fs), FONT, (i == 0)
            c.paragraphs[0].paragraph_format.space_after = Pt(0)
    three_line(tb)
    add_rule(tb, tb.rows[0], 'top', 8)
    add_rule(tb, tb.rows[0], 'bottom', 4)
    add_rule(tb, tb.rows[-1], 'bottom', 8)
    if note:
        para(doc, note, size=9, after=10)


TITLE = ('One plate per condition: a protocol for deciding whether plate-level inference '
         'is identifiable in plate-based single-cell transcriptomics')

ABSTRACT = (
    'Plate-based single-cell RNA sequencing is commonly run as one 384-well plate per '
    'condition, so the plate and the condition are the same factor, yet cells are counted as '
    'the sample size. We describe a '
    'protocol that takes the intraclass correlation (ICC) of a within-plate slope as input '
    'and returns k80, the smallest number of plates at which the between-plate variance τ² '
    'can be distinguished from zero, together with the minimum detectable effect. Applied to public viscRNA-Seq data of dengue virus (DENV, 12 plates) '
    'and Zika virus (ZIKA, 8 plates), the protocol gives k80 of 32, 14 and 5 plates at ICC '
    '0.50, 0.65 and 0.87; the subsets that pass the load and cell floors retain 8 DENV and 3 '
    'to 4 ZIKA plates, so the design is below its own threshold: the power to reject τ² = 0 is '
    '59% rather than 80%. Four standard errors for one '
    'slope differ five-fold and a cell-level p = 6 × 10⁻¹⁸ becomes 0.093 once cells are '
    'clustered by plate. Below k80 a nominal 5% z interval rejects up to 17% of the time at '
    'three plates, which a t interval on k − 1 degrees of freedom corrects to 2 to 5%. Across '
    'the transcriptome only 19.8% of cell-level significant genes with a plate-level estimate '
    'still exclude zero, and what a gene retains follows its effect size relative to the '
    'plate-level variance, not its cell-level p. The threshold is released as an R '
    'function with a lookup table, so a laboratory can budget plates before libraries are made.'
)

KEYPOINTS = [
    'With one plate per condition the plate is not a nuisance factor but the experimental '
    'condition itself, so no post hoc standard error can separate the two.',
    'k80 turns an observed ICC into a plate budget: 32, 14 and 5 plates at ICC 0.50, 0.65 and '
    '0.87 in the calibration reported here.',
    'Below k80, nominal 5% z intervals are too narrow, rejecting up to 17% of the time at '
    'three plates, and a t interval on k − 1 degrees of freedom restores 2 to 5%.',
    'The protocol is distributed as an R function with a lookup table and returns a design '
    'decision before data are generated.',
]

INTRO = [
    ('p', 'Plate-based single-cell RNA sequencing was designed for samples in which cells are '
          'scarce: single cells are sorted into 384-well plates and processed well by well, so '
          'that full-length transcripts, and with them viral reads, can be counted [1,2]. The '
          'convention travelled into virology unchanged, and with it a statistical habit: the '
          'number of cells is reported as the sample size. Cells that share a plate also share '
          'a sorting run, a lysis, a reverse transcription and one batch of reagents, so they '
          'are not independent replicates of anything [1,3]. The consequence for differential '
          'expression is well documented: p values computed over cells are anti-conservative, '
          'and the inflation grows with the intraclass correlation (ICC) and with the number '
          'of cells per cluster [4,5,6,7,8,9].'),
    ('p', 'Two failures are easily conflated here, and only the second is what k80 measures. '
          'With one plate per condition the plate and the condition are the same variable, so '
          'the condition effect is not identifiable at all in the strict sense: no estimator '
          'recovers it, however many cells are added. With a handful of plates the effect is '
          'identifiable, but its between-plate variance is estimated so imprecisely that the '
          'claim does not generalise. Throughout this paper identifiability means the second, '
          'operationally the fraction of simulated replicates in which the interval for τ² '
          'excludes zero, which is a statement about power rather than about aliasing.'),
    ('p', 'Designs in single-cell virology push this structure to its limit, because the plate '
          'is usually the condition. A typical experiment sorts one plate per time point and '
          'multiplicity of infection (MOI): twelve plates for four time points at three MOIs '
          'in dengue virus (DENV), eight for Zika virus (ZIKA), because the highest MOI could '
          'not be sorted. Every plate then carries a single condition, and condition is '
          'perfectly collinear with plate. Under that design the between-plate variance and '
          'the condition-level variance are one quantity, and no post hoc standard error can '
          'separate them. The question a user actually faces is therefore prior to the choice '
          'of estimator: with how many plates does a plate-level quantity become estimable at '
          'all?'),
    ('p', 'Existing tools answer neighbouring questions. Cluster-robust standard errors and '
          'mixed models with a plate random effect estimate the precision of a coefficient '
          'given the clusters that exist [5,6,9], and are optimistic when clusters number '
          'fewer than about ten [4,9]. Pseudobulk aggregation moves the test to the plate and '
          'is often recommended for that reason, although the two benchmark studies disagree '
          'on how much is lost: one finds pseudobulk conservative relative to mixed models '
          '[12], the other finds it no worse than dedicated single-cell methods in nested '
          'settings [14]. Analytic power tools accept the ICC and return power or sample size '
          'at the cell level [15,16]; simulation tools for single-cell design return power '
          'across individuals and cells per individual [23,24,25,26]. None of them returns the '
          'quantity that decides the design here, namely the number of independent units at '
          'which the between-unit variance itself becomes estimable.'),
    ('p', 'We describe a protocol that does, and demonstrate it end to end on public data. The '
          'conceptual precedent is Aarts et al. [22], who showed that power in nested designs '
          'depends on the number of independent clusters and not on the number of '
          'observations. Our protocol takes three inputs a laboratory already has or can '
          'estimate, the ICC of a within-plate slope, its within-plate variance and the cells '
          'per plate, and returns k80, the minimum detectable effect at the same settings, and '
          'a decision rule for what may be claimed when k < k80. The threshold is released as '
          'an R function with a lookup table. We then apply the protocol to the DENV and ZIKA '
          'data, to a transcriptome-wide screen, and to an independent VEEV dataset used only '
          'for direction.'),
]

PROBLEM = [
    ('h1', '2  The problem, stated exactly'),
    ('p', 'Let y_ij be the response of cell i on plate j and L_ij its log viral load. The model '
          'fitted within each plate is y_ij = a_j + b_j L_ij + c S_ij + d G_ij + e_ij, with S '
          'and G cell-cycle scores. The quantity of interest is the slope b. Three variances '
          'compete: the sampling variance of a cell around its plate line, the within-plate '
          'variance of the slope estimates vw, and the between-plate variance of the true '
          'slopes τ². The ICC of the slope is τ²/(τ² + vw).'),
    ('p', 'The first consequence is arithmetic. If every plate carries a different condition, '
          'the plate-level mean of b is the condition effect and τ² is the condition-by-plate '
          'interaction, with no residual degree of freedom to separate them. Adding plate-level '
          'covariates for time and MOI does not help: with twelve plates and twelve '
          'combinations such a model only reallocates the same variance, and we do not report '
          'it as independent evidence.'),
    ('p', 'The second consequence concerns resolution. The variance of the pooled slope is '
          'approximately (τ² + vw)/k, so precision is bought with plates, and cells buy almost '
          'nothing once τ² dominates, since adding cells shrinks only vw. The uncertainty of '
          'τ² itself also depends on k, and that dependence is where a threshold comes from. '
          'If the interval for τ² includes zero, a plate-level slope may still be reported, but '
          'the claim that it generalises to other plates is not supported, and a prediction '
          'interval rather than a confidence interval is the honest summary [11].'),
]

PROTOCOL = [
    ('h1', '3  The protocol'),
    ('h2', '3.1  Step 1: fit each plate separately'),
    ('p', 'Fit the model above in every plate with enough cells and a non-degenerate load '
          'range, and keep the slope, its standard error and the cell count. Two floors matter '
          'and should be declared: fifteen cells per plate for the plate-level meta-analysis '
          'and five cells per plate for the sensitivity model with a plate random slope, the '
          'mixed model reported in Table S2, in which a slope '
          'cannot be estimated from fewer than three distinct load values. Report the per-plate '
          'table and not only its summary: when there is one plate per condition the per-plate '
          'table is the experiment, and its rows are conditions rather than replicates.'),
    ('h2', '3.2  Step 2: decompose the slope variance and read the ICC'),
    ('p', 'Pool the slopes by random effects, DerSimonian-Laird here [8], with a Hartung-Knapp '
          'interval [20] and a prediction interval [11], and record τ², vw and I². Report the '
          'pooled slope with a t interval and a two-sided t test on k − 1 degrees of freedom, '
          'the same rule used for the gene grades in Step 6, and quote the Wald z result only '
          'for comparison. Bootstrap '
          'the plate-level slopes for an interval on τ². With small k, I² is itself biased '
          'upwards [10], so it should not be read as the proportion of explainable '
          'heterogeneity. Report the ICC as an input to Step 3 together with its interval: in '
          'the data used here every interval for τ² includes zero, which is the point rather '
          'than a defect, since the ICC is used as a design parameter and not as evidence that '
          'heterogeneity exists.'),
    ('h2', '3.3  Step 3: simulate the threshold k80 and the minimum detectable effect'),
    ('p', 'Simulate k plates with vw fixed at its observed value, a true τ² back-solved from the '
          'target ICC, cells per plate as observed, and both a random slope and plate-level '
          'sampling noise per plate; omitting the latter underestimates τ² by about one '
          'within-plate variance. With 20 000 replicates per grid cell, identifiability is the '
          'fraction in which the lower bound of the 95% interval for τ² exceeds zero, computed '
          'on the chi-square pivot interval for Cochran Q, whose bound exceeds zero exactly '
          'when Q > χ²(0.975, df). That is the interval form of the test; the power treatment of '
          'Jackson and Turner [27] uses the 0.95 quantile of the same statistic, so k80 is the '
          'more demanding of the two by one tail. The same replicates record the fraction whose '
          't interval for the slope, on k − 1 degrees of freedom, excludes zero, from which the '
          'minimum detectable effect (MDE) is read at '
          '80% power. k80 is the smallest k reaching 80% identifiability. The kernel is old: '
          'k80 is the power of the Q test against τ² > 0, for which a power treatment exists '
          '[27], and the protocol only rewrites it as a threshold on plate number. Because the '
          'criterion is scale-free, k80 depends only on the ICC, once cells per plate are enough '
          'for the normal approximation behind vw, so halving or doubling vw with '
          'τ² leaves it unchanged.'),
    ('h2', '3.4  Step 4: decide what may be claimed'),
    ('p', 'If k is at least k80, a plate-level slope with a random-effects interval is '
          'reportable, and the prediction interval describes what another set of plates might '
          'give. If k is below k80, three statements remain defensible and two do not. '
          'Defensible: the pooled slope over the plates that exist, with its interval, as a '
          'description of these conditions; the direction, if it agrees across all four '
          'standard errors; and the prediction interval, which usually includes zero and should '
          'be shown. Not defensible: a claim that the effect generalises across plates, and a '
          'claim of significance that rests on cells as the sample size. Below k80 a nominal 5% '
          'z interval is too narrow, and a t interval on k − 1 degrees of freedom is the '
          'minimum correction; with three plates that takes the rejection rate from 16.7% to '
          '2.4%.'),
    ('h2', '3.5  Step 5: carry the same logic to the transcriptome'),
    ('p', 'Repeat Steps 1 and 2 for every gene, then split each gene by plate and grade it: A '
          'if the same-direction fraction is at least 0.75 with p < 0.05 and I² < 0.5, B for '
          'the same direction and significance with I² of at least 0.5, D if the fraction is at '
          'most 0.5, C otherwise. The p is a t test on k − 1 degrees of freedom for the pooled '
          'plate-level slope, the same correction as in Step 4, not a normal p; at three plates '
          'the difference is large (Section 5). Grades A and B differ only in heterogeneity, C '
          'and D only in whether direction is stable; I² is used as a split point although it is '
          'biased upwards at small k, so a grade is a description of the matrix and not a test '
          'that τ² exceeds zero. The proportion surviving is a property of the matrix, '
          'not a survival rate for any published gene list.'),
]

EXAMPLE = [
    ('h1', '4  Worked example: DENV and ZIKA'),
    ('h2', '4.1  Data and design'),
    ('p', 'We reanalysed the public viscRNA-Seq data of Zanini et al. [28] (elife-32942): single '
          'cells sorted by FACS '
          'into 384-well plates, modified Smart-seq2 libraries, NextSeq 500 sequencing. DENV '
          'comprises 12 plates (4 time points at MOI 0, 1 and 10) and ZIKA 8 plates (4 x 2). '
          'Each time point and MOI combination is exactly one plate. Filtering on at least 200 '
          'detected genes leaves 1 351 DENV and 901 ZIKA cells, 995 and 298 of them infected. '
          'Viral load is viral reads per million host transcripts, the original definition; raw '
          'read counts serve only as a sensitivity analysis, because they carry sequencing '
          'depth and depth varies with plate. An independent DENV replicate at about one fifth '
          'the sample size was reported by the original authors but not released, so it is not '
          'an available plate.'),
    ('h2', '4.2  One slope, four standard errors'),
    ('p', 'Among DENV cells with load of at least 5 (n = 922, 8 plates) expression of HMGB1 '
          'falls with load (Figure 1 and Table 1). The point estimate is nearly identical under '
          'four standard errors '
          'that differ five-fold: −0.0656 (SE about 0.008, p = 6 × 10⁻¹⁸) ignoring plate, '
          '−0.0656 (SE 0.0390, p = 0.093) with cluster-robust errors, −0.0717 (SE 0.0124, p = '
          '8 × 10⁻⁹) in the mixed model, and −0.0576 (95% CI −0.1089 to −0.0064, p = 0.033; '
          '−0.1128 to −0.0025, p = 0.043 after Hartung-Knapp) at the plate level. No estimator '
          'reverses the sign; the disagreement is entirely in width. The plate-level '
          'average excludes zero, but the prediction interval runs from −0.1915 to +0.0763, so '
          'another set of plates could give zero or a positive slope. ZIKA agrees in direction: '
          '−0.1105 in the mixed model (n = 234, 4 plates at the five-cell floor) and −0.0759 '
          '(95% CI −0.2700 to +0.1182) at the plate level (k = 3, n = 222 at the fifteen-cell '
          'floor).'),
    ('h2', '4.3  The ICC and the threshold'),
    ('p', 'Decomposing slope variance by plate gives τ² = 0.00253 and vw = 0.00134 for DENV, '
          'hence ICC = 0.65, and 0.00533 and 0.00306 for ZIKA at three and four plates, hence '
          '0.87 and 0.82. All bootstrap intervals for τ² include zero, with ICC intervals of 0 '
          'to 0.80 and 0 to 0.95. Simulating the protocol at these values (Table 2) gives k80 of 32 '
          'plates at ICC 0.50, 14 at 0.65 and 5 at 0.87, with identifiability of 60% at 3 '
          'plates, 74% at 4 and 83% at 5. The present design therefore sits below its own '
          'threshold even under the most permissive reading: treating the 8 DENV conditions as '
          'replicates, identifiability is 59% against a requirement of 14, and the 3 and 4 '
          'usable ZIKA plates reach 60% and 74% against 5.'),
    ('h2', '4.4  Two quantities that move in opposite directions'),
    ('p', 'k80 and the MDE pull against each other. A higher ICC separates τ² from zero more '
          'easily, so k80 falls; the same higher ICC '
          'raises the MDE at a fixed number of plates. The MDE is 0.0716 for DENV at 8 plates '
          'and ICC 0.65, 0.2117 for ZIKA at 4 plates and 0.3239 at 3, and the observed slopes '
          'of −0.0576, −0.0447 and −0.0759 correspond to 80%, 21% and 23% of those values '
          '(Figure 2B). '
          'Reading only the MDE makes the design look barely adequate; reading only k80 makes '
          'the effect look null. Both readings are correct and neither is sufficient: '
          'improving either requires more independent plates, since adding cells shrinks only '
          'vw. This is why the threshold and the MDE must come from the same simulation, and '
          'why a table of k80 alone is not a design tool.'),
    ('h2', '4.5  Type I error and the correction below k80'),
    ('p', 'At a zero average effect but with between-plate heterogeneity at the observed level, '
          'the rejection rate of a nominal 5% z interval, a normal critical value on the '
          'plate-level pooled slope rather than t on k − 1 degrees of freedom, falls with '
          'plates: 16.7% at 3, 13.5% '
          'at 4 and 8.8% at 8 at ICC 0.87, returning to 2.4%, 3.9% and 4.8% with a t interval '
          'on k − 1 degrees of freedom. The threshold is therefore not an artefact of a runaway '
          'test, and the correction needed below k80 is the standard small-sample one '
          '[4,9,20].'),
    ('h2', '4.6  Robustness to well position and to other viruses'),
    ('p', 'Nine of the eleven per-plate slopes of Table S1, eight DENV and three ZIKA plates at '
          'load of at least 5 with 15 cells or more, are negative, but each plate is one '
          'condition, so '
          'that is not consistency evidence. Adding row, column and edge indicators '
          'made the position terms jointly significant on 3 of 11 plates while the median '
          'absolute change in the load slope was 0.0083 and the pooled mean moved from −0.0670 '
          'to −0.0707 without a sign change: position contributes within-plate variance rather '
          'than slope bias. In the QIC-seq data of Dupzyk et al. [29] (E-MTAB-15272), four '
          'flaviviruses (DENV, WNV, YFV, LGTV) in Huh7.5.1 cells, '
          'HMGB1 again fell with load (strict-scale rho of −0.435, −0.585, −0.230 and −0.530; '
          'high-to-low load expression ratios of 0.689, 0.556, 0.830 and 0.401), but cells there '
          'are organised by plate or CRISPR library and the data support direction only.'),
]

TRANSCRIPTOME = [
    ('h1', '5  Transcriptome-wide check'),
    ('p', 'Repeating the protocol for all genes in the same subset, DENV detected 21 093 genes in '
          'at least 10 cells, could test 19 469 of them at the cell level, the remaining 1 624 '
          'having too few cells or no variance, and had a valid per-plate standard error on all 8 '
          'plates for 15 438 of the 19 469. Cell-level p of '
          'less than 0.05 applied to 34.0% (6 616 genes), and 6 137 of these had a plate-level '
          'estimate; of those only 19.8% (1 216) still excluded zero and 28.1% (1 726) changed '
          'sign. The inflation is not universal: across all 19 469 DENV genes the median ratio '
          'of cluster-robust to cell-level standard error is 1.07, the 95th percentile 2.98 and '
          'the maximum 6.91, and among the 15 438 genes with a plate-level standard error, the '
          'subset drawn in Figure 3A, the median is 1.18, with HMGB1 at 4.90 in that tail. What '
          'a gene retains follows that ratio: among the '
          '6 137 the share whose interval still excludes zero rises from 12.0% in the lowest '
          'quintile of the standard-error ratio to 36.0% in the highest, and effect size adds to '
          'it (odds ratio 1.53 per SD of |b| against 1.35 per SD of the ratio), so the '
          'cell-level p value alone does not decide survival.'),
    ('p', 'ZIKA is not comparable gene for gene: it detected 19 673 genes, tested 14 433, the '
          'other 5 240 having no cell-level test, and of 4 143 cell-level significant genes with '
          'a plate-level estimate 37.6% (1 556) excluded zero. That larger share is not better '
          'identifiability: with k = 3 the DerSimonian-Laird τ² is truncated at zero for 61.6% '
          'of the 19 673 ZIKA genes against 48.3% of 21 093 DENV genes (57.5% and 44.1% among '
          'estimable subsets), intervals narrow accordingly and more genes pass. Reading cell '
          'counts as the sample size overstates precision, most severely for genes with a high '
          'ICC.'),
    ('p', 'Removing clusters and grading instead, the DENV distribution is A 907 (4.3%), B 274 '
          '(1.3%), C 15 787 (74.8%) and D 4 125 (19.6%), with A and B together at 5.6%; ZIKA '
          'gives 152 (0.8%), 4 (0.02%), 18 404 (93.6%) and 1 113 (5.7%), with A and B at '
          '0.8% (Table 3 and Figure 4). One gene in eighteen in DENV and one in a hundred and '
          'thirty in ZIKA '
          'keeps both direction and significance, and the graded p is a t test on k − 1 degrees '
          'of freedom, so a normal p would have passed 9.7% and 9.1% instead. Because grading '
          'uses the upper-versus-lower tertile contrast while the cell-level test uses the '
          'continuous slope, the 1 216 genes whose interval excludes zero and the 1 181 grade A '
          'and B genes overlap only partly, 759 in both and 457 in the first only, and the two '
          'counts should not be combined.'),
    ('p', 'The genes of the cluster narrative fail in both viruses, DENV first and ZIKA in '
          'brackets: CXCL10 0.001 (p = 0.64) and 0.007 (0.49), NFKB2 0.001 (0.72) and 0.008 '
          '(0.31), NFKB1 0.007 (0.40) and 0.036 (0.10). '
          'The endoplasmic-reticulum stress axis keeps its direction while varying in '
          'magnitude: DDIT3 (b = 0.129, p = 0.039), HERPUD1 (0.160, 0.030) and HMGB1 (−0.058, '
          '0.033; I² = 0.71) stay in grade B, while TRIB3 (0.133, 0.070) and ATF3 (0.036, 0.057) '
          'drop to C once the pooled p is a t on seven degrees of freedom. RELB (0.017, 0.011), '
          'ISG15 (−0.040, 0.036) and SOCS2 (0.004, 0.043) reach grade A (Table S3).'),
]

VEEV = [
    ('h1', '6  Directional check in an independent dataset'),
    ('p', 'ViscRNA-Seq of VEEV (TC-83) infection in U-87 MG cells [21] shares the platform and '
          'the plate_well naming with the DENV data, with 2 301 cells on 6 plates: one plate per '
          'time point (0.5, 1.5, 4, 6, 12 and 24 h), no mock plate, and no MOI field in the '
          'released metadata, so MOI cannot be checked. Filtering by the original '
          'criteria (total reads above 300 000, more '
          'than 500 genes detected) retains 1 930 cells; the ERCC criterion could not be '
          'applied because the public count table has no ERCC rows. HMGB1 fell with load at 12 '
          'h (b = −0.129, SE 0.057, p = 0.026) and 24 h (−0.231, 0.098, 0.020) but not at 6 h, '
          'where only 12 cells were load-positive; pooling the three informative plates (n = '
          '277) gave −0.185 (SE 0.043, p = 0.050) (Table S4). In the twelve-gene panel the only '
          'gene that '
          'rose with load and reached significance was TNFAIP3 (+0.293, p = 0.038); HERPUD1 moved '
          'in the opposite direction and also reached significance (−0.259, p = 0.037), and the '
          'other ten, the closest being ISG15 (0.051) and NFKBIA (0.056), did not. The 0.5, 1.5 '
          'and 4 h plates contain no load-positive '
          'cells, so only the remaining three carry load variation; plate still maps one-to-one '
          'onto time across all six, and with three informative plates neither ICC nor τ² is '
          'estimable and k80 cannot be '
          'evaluated: the check is directional and repeats the design defect rather than '
          'removing it.'),
]

DISCUSSION = [
    ('h1', '7  Discussion'),
    ('p', 'The protocol does not add a new estimator. It makes explicit a step that current '
          'practice leaves implicit: before asking how precise a plate-level slope is, ask '
          'whether the quantity that governs its precision can be estimated at all. Framed '
          'that way, k80 is not a competitor of cluster-robust inference but the budget such '
          'inference requires, and the failure mode it prevents is specific. Below k80 the '
          'point estimate is not wrong; the interval is, and it is wrong in the direction that '
          'favours the hypothesis, because a truncated τ² narrows the interval and lets more '
          'genes pass.'),
    ('p', 'The distinction from existing work is one of estimand. Cluster-robust and '
          'mixed-model standard errors, and pseudobulk aggregation, all answer a question '
          'conditional on the clusters that exist [5,6,9,12,13,14]. Analytic power tools that '
          'accept an ICC answer a question about cell-level differential expression at a given '
          'number of individuals [15,16], and simulation tools for single-cell design return '
          'power across individuals and cells rather than a threshold on independent units '
          '[23,24,25,26]. k80 is defined on the identifiability of τ² itself, which is why it '
          'can be stated as a number of plates, and the same simulation returns the MDE so '
          'that the two are read together.'),
    ('p', 'Two cautions belong with the protocol. First, the ICC is an estimate, and with three '
          'to eight plates its interval is wide; the threshold should be recomputed across that '
          'interval rather than at the point estimate and reported as a range. Second, the '
          'protocol assumes that plates are exchangeable apart from the condition, which is '
          'exactly what one plate per condition denies. That assumption cannot be tested from '
          'the same data, and the prediction interval is the only honest statement about it. '
          'Operationally, the ICC estimated here is the spread of condition-level slopes, so '
          'k80 = 14 for DENV answers the question a laboratory asks before sorting, how many '
          'exchangeable plates a between-plate variance of this size would need; it is not a '
          'licence to read these twelve plates as replicates.'),
    ('p', 'For practice the implication is a design rule rather than a reporting rule. If a '
          'plate-level claim is intended, the number of plates must reach k80 at the ICC '
          'expected for the system, which for the values observed here means far more plates '
          'than virology studies typically use; if the number of plates cannot be increased, '
          'the claim should be restricted to the conditions measured, stated with a prediction '
          'interval, and not extended to cells. The same arithmetic explains why cluster '
          'comparison on such data so often recovers plate boundaries: with one plate per '
          'condition a cluster difference is a plate difference [17,18,19], and the enrichment '
          'attached to it inherits the confounding.'),
]

LIMITS = [
    ('h1', '8  Limitations'),
    ('p', 'Independent reproduction is bounded by what is released. Plate and well are '
          'recoverable from the cell identifiers in these datasets, but the plate-to-condition '
          'mapping is not released as a table, and time and MOI map one-to-one onto plates; the '
          'VEEV count table retains only host genes, so ERCC cannot be recomputed. A third '
          'party can therefore rebuild plate-level estimates but must re-infer the mapping, '
          'and we report no external validation. We recommend that plate-based studies release '
          'plate-level metadata, that is plate identifier, sorting date, lysis batch and '
          'condition mapping, together with their data.'),
    ('p', 'The calibration is simulation-based and its grid is coarse: ICC 0.82 has no grid '
          'cell and is read from 0.87, which makes five plates a lower bound and the '
          'corresponding MDE an upper bound. The threshold was evaluated on two viruses in one '
          'cell line; other systems may have ICCs outside the simulated range, in which case '
          'the curve should be recomputed with the observed values rather than interpolated.'),
]

AVAIL = [
    ('h1', 'Data availability'),
    ('p', 'No new experimental data were generated. The primary data are the public '
          'supplementary material of elife-32942 [28], the public series GSE145815 [21] and the '
          'QIC-seq series E-MTAB-15272 [29]. All '
          'intermediate tables (the v4 to v9 TSV series), the analysis scripts (R scripts 01 to '
          '48, including the k80() function in R/k80.R) and the threshold lookup table are '
          'deposited in a public repository (https://github.com/<to be completed>/plate-'
          'identifiability; archived copy at Zenodo DOI 10.5281/zenodo.<to be completed>).'),
]

COI = ('The authors declare that they have no competing interests. No funder had any role in '
       'the design of the study, the analysis or the decision to submit.')

BIOS = [
    'Weiran Wang, PhD, works in the Department of Disinfection Surveillance and Vector Control, '
    'Hangzhou Center for Disease Control and Prevention. Research interests: single-cell '
    'transcriptomics of vector-borne viruses, and the statistical design of plate-based '
    'infection experiments.',

    'Bing Wang, PhD, works in the same department. Research interests: virus-host transcriptomics, '
    'and the design and analysis of single-cell infection experiments and of the variance '
    'structure they carry.',

    'Min Lu, PhD, works in the same department. Research interests: vector control and disinfection '
    'surveillance, with a focus on the quantitative analysis of single-cell data and on '
    'hierarchical models for plate effects.',

    'Hui Jin, MS, is the corresponding author, in the Department of Disinfection Surveillance '
    'and Vector Control, Hangzhou Center for Disease Control and Prevention, and in the '
    'Zhejiang Key Laboratory of Multi-Omics in Infection and Immunity.',
]

REFS = [
    'Hurlbert S H. Pseudoreplication and the design of ecological field experiments. '
    'Ecological Monographs, 1984, 54(2): 187-211.',
    'Tung P, Blischak J D, Hsiao C J, et al. Batch effects and the effective design of '
    'single-cell gene expression studies. Scientific Reports, 2017, 7: 39921.',
    'Lun A T L, Marioni J C. Overcoming confounding plate effects in differential expression '
    'analyses of single-cell RNA-seq data. Biostatistics, 2017, 18(3): 451-464.',
    'Bell R M, McCaffrey D F. Bias reduction in standard errors for linear regression with '
    'multi-stage samples. Survey Methodology, 2002, 28(2): 169-179.',
    'Cameron A C, Miller D L. A practitioner\u2019s guide to cluster-robust inference. '
    'Journal of Human Resources, 2015, 50(2): 317-372.',
    'MacKinnon J G, Webb M D. The wild bootstrap for few (treated) clusters. The Econometrics '
    'Journal, 2018, 21(2): 114-135.',
    'Pustejovsky J E, Tipton E. Small-sample methods for cluster-robust variance estimation '
    'and hypothesis testing in fixed effects models. Journal of Business and Economic '
    'Statistics, 2018, 36(4): 672-683.',
    'Veroniki A A, Jackson D, Viechtbauer W, et al. Methods to estimate the between-study '
    'variance and its uncertainty in meta-analysis. Research Synthesis Methods, 2016, 7(1): '
    '55-79.',
    'Imbens G W, Koles\u00e1r M. Robust standard errors in small samples: some practical '
    'advice. Review of Economics and Statistics, 2016, 98(4): 701-712.',
    'von Hippel P T. The heterogeneity statistic I\u00b2 can be biased in small meta-analyses. '
    'BMC Medical Research Methodology, 2015, 15: 35.',
    'IntHout J, Ioannidis J P A, Rovers M M, et al. Plea for routinely presenting prediction '
    'intervals in meta-analysis. BMJ Open, 2016, 6(7): e010247.',
    'Zimmerman K D, Espeland M A, Langefeld C D. A practical solution to pseudoreplication '
    'bias in single-cell studies. Nature Communications, 2021, 12: 738.',
    'Squair J W, Gautier M, Kathe C, et al. Confronting false discoveries in single-cell '
    'differential expression. Nature Communications, 2021, 12: 5692.',
    'Hafner L, Sturm G, Lumpp S, et al. Single-cell differential expression analysis between '
    'conditions within nested settings. Briefings in Bioinformatics, 2025, 26(4): bbaf397.',
    'Hsu C, Liu Q, Shyr Y. A distribution-free and analytic method for power and sample size '
    'calculation in single-cell differential expression. Bioinformatics, 2024, 40(9): '
    'btae540.',
    'Zimmerman K D, Langefeld C D. Hierarchicell: an R-package for estimating power for tests '
    'of differential expression with single-cell data. BMC Genomics, 2021, 22: 319.',
    'Swaminath S, Russell A B. The use of single-cell RNA-seq to study heterogeneity at '
    'varying levels of virus-host interactions. PLOS Pathogens, 2024, 20(1): e1011898.',
    'Ratnasiri K, Wilk A J, Lee M J, et al. Single-cell RNA-seq methods to interrogate '
    'virus-host interactions. Seminars in Immunopathology, 2023, 45(1): 71-89.',
    'Baran-Gale J, Chandra T, Kirschner K. Experimental design for single-cell RNA sequencing. '
    'Briefings in Functional Genomics, 2018, 17(4): 233-239.',
    'Matuschek H, Kliegl R, Vasishth S, et al. Balancing Type I error and power in linear '
    'mixed models. Journal of Memory and Language, 2017, 94: 305-315.',
    'Yao Z, Zanini F, Kumar S, et al. The transcriptional landscape of Venezuelan equine '
    'encephalitis virus (TC-83) infection. PLoS Neglected Tropical Diseases, 2021, 15(3): '
    'e0009306.',
    'Aarts E, Verhage M, Veenvliet J V, et al. A solution to dependency: using multilevel '
    'analysis to accommodate nested data. Nature Neuroscience, 2014, 17(4): 491-496.',
    'Schmid K T, H\u00f6llbacher B, Cruceanu C, et al. scPower accelerates and optimizes the '
    'design of multi-sample single cell transcriptomic studies. Nature Communications, 2021, '
    '12: 6625.',
    'Su K, Wu Z, Wu H. Simulation, power evaluation and sample size recommendation for '
    'single-cell RNA-seq. Bioinformatics, 2020, 36(19): 4860-4862.',
    'Vieth B, Ziegenhain C, Parekh S, et al. powsimR: power analysis for bulk and single cell '
    'RNA-seq experiments. Bioinformatics, 2017, 33(21): 3486-3488.',
    'Li W V, Li J J. A statistical simulator scDesign for rational scRNA-seq experimental '
    'design. Bioinformatics, 2019, 35(14): i41-i50.',
    'Jackson D, Turner R. Power analysis for random-effects meta-analysis. Research Synthesis '
    'Methods, 2017, 8(3): 290-302.',
    'Zanini F, Pu S-Y, Bekerman E, et al. Single-cell transcriptional dynamics of flavivirus '
    'infection. eLife, 2018, 7: e32942.',
    'Dupzyk A J, Waldman B S, Zengel J, et al. Dissecting the host determinants of '
    'orthoflavivirus infection using QIC-seq. PLOS Pathogens, 2026, 22(6): e1014279.',
]

TABLE1 = [
    ['Virus (subset)', 'Plates k', 'Cells n', 'Plate-level b', '95% CI (t, k - 1)', 'p (t, k - 1)', 'tau2', 'ICC'],
    ['DENV (>=5, >=15/plate)', '8', '922', '-0.0576', '-0.1089 to -0.0064', '0.033', '0.00253', '0.654'],
    ['DENV (>=1, >=15/plate)', '9', '985', '-0.0373', '-0.0792 to +0.0047', '0.075', '0.00174', '0.511'],
    ['ZIKA (>=5, >=15/plate)', '3', '222', '-0.0759', '-0.2700 to +0.1182', '0.234', '0.00533', '0.866'],
    ['ZIKA (>=1, >=15/plate)', '4', '285', '-0.0447', '-0.1408 to +0.0513', '0.235', '0.00306', '0.821'],
]

TABLE2 = [
    ['ICC', 'k80 (plates)', 'MDE at design k', 'Calibrating row'],
    ['0.50', '32', 'not applicable', 'low-correlation control'],
    ['0.65', '14', '0.0716 at k = 8', 'DENV, load >=5 (observed 0.6537)'],
    ['0.82', 'read from 0.87 grid (lower bound)', '0.2117 at k = 4 (on the 0.87 grid, upper bound)', 'ZIKA, load >=1 (0.8208, no grid cell)'],
    ['0.87', '5', '0.3239 at k = 3', 'ZIKA, load >=5 (observed 0.8660)'],
]

TABLE3 = [
    ['Grade', 'DENV n (%)', 'ZIKA n (%)', 'Criterion'],
    ['A', '907 (4.3)', '152 (0.8)', 'same-direction fraction >=0.75, p < 0.05, I2 < 0.5'],
    ['B', '274 (1.3)', '4 (0.02)', 'same direction and significance, I2 >= 0.5'],
    ['C', '15 787 (74.8)', '18 404 (93.6)', 'neither A nor D'],
    ['D', '4 125 (19.6)', '1 113 (5.7)', 'same-direction fraction <=0.5'],
]

FIGLEGS = [
    ('Figure 1  Four standard errors for one slope, in both viruses',
     'From top to bottom, cell level ignoring plate, cluster-robust cell level, mixed model with '
     'a plate random intercept and plate-level random-effects meta-analysis; the dashed line is '
     'zero. All rows use the load >=5 subset: in DENV the same 922 cells on 8 plates, in ZIKA '
     '234 cells on 4 plates for the three cell-level and mixed-model rows and 222 cells on 3 '
     'plates for the plate-level row, whose estimate therefore sits apart. Widths differ '
     'five-fold in DENV and the point estimates agree in sign.'),
    ('Figure 2  Number of plates, ICC and identifiability of heterogeneity',
     'A: fraction with a tau2 interval lower bound above zero against the number of plates k, '
     'with the 80% line dashed; k80 is 32, 14 and 5 at ICC 0.50, 0.65 and 0.87, and the diamond '
     'and triangle mark the observed DENV (k = 8, 59%) and ZIKA (k = 3, 60%) positions. B: '
     'minimum detectable slope from the same replicates at 80% power with a t interval on k - 1 '
     'degrees of freedom.'),
    ('Figure 3  Scale dependence at the transcriptome level',
     'A: ratio of cluster-robust to cell-level standard error for the 15 438 DENV genes with an '
     'estimable plate-level slope, median 1.18. B: fate of the 6 137 cell-level significant '
     'genes at the plate level, share whose interval excludes zero (1 216), whose interval '
     'includes zero without a sign reversal (3 332) or whose slope changes sign (1 726); the '
     'three categories are of the same 6 137 genes and 137 genes are counted both as excluding '
     'zero and as changing sign. HMGB1 lies at 4.90, above the 95th percentile of A.'),
    ('Figure 4  What remains after splitting by plate',
     'A: cell-level logFC against the same-direction plate fraction, with the 0.75 threshold '
     'dashed and 7 genes labelled. B: grade composition, grades above 15% labelled; A + B is '
     '5.6% of 21 093 DENV genes and 0.8% of 19 673 ZIKA genes.'),
]

# ------------------------------------------------------------------- build
doc = Document()
setup(doc)
para(doc, 'Briefings in Bioinformatics - Problem Solving Protocol', bold=True, size=11, after=16)
para(doc, TITLE, bold=True, size=14, after=12)
para(doc, 'Weiran Wang 1,2, Bing Wang 1,2, Min Lu 1,2, Hui Jin 1,2', after=4)
para(doc, '1  Department of Disinfection Surveillance and Vector Control, Hangzhou Center for '
          'Disease Control and Prevention (Hangzhou Health Supervision Institution), Hangzhou, '
          'Zhejiang, People\u2019s Republic of China.', size=9.5, after=2)
para(doc, '2  Zhejiang Key Laboratory of Multi-Omics in Infection and Immunity, Hangzhou Center '
          'for Disease Control and Prevention (Hangzhou Health Supervision Institution), '
          'Hangzhou, Zhejiang, People\u2019s Republic of China.', size=9.5, after=6)
para(doc, 'Correspondence: Hui Jin, MS, Department of Disinfection Surveillance and Vector '
          'Control, Hangzhou Center for Disease Control and Prevention, No. 568 Mingshi Road, '
          'Hangzhou 310021, Zhejiang, People\u2019s Republic of China. Telephone: '
          '+86-571-88000539. E-mail: jinhui1206@163.com', size=9.5, after=2)
para(doc, 'Funding: This research was supported by the Hangzhou Joint Fund of Zhejiang Provincial '
          'Natural Science Foundation of China (Grant No. LHZQN25H190003), the '
          'Zhejiang Provincial Key Laboratory Construction Project (Grant No. 2024ZY01026), and '
          'the Construction Fund of Key Medical Disciplines of Hangzhou (Grant No. 2025HZGF13). '
          'The funders had no role in study design, data collection, analysis and interpretation, '
          'writing of the report, or the decision to submit the article for publication.',
     size=9.5, after=2)
para(doc, 'Running title: One plate per condition', after=2)
para(doc, 'Keywords: single-cell RNA sequencing; pseudoreplication; intraclass correlation; '
          'random-effects meta-analysis; experimental design; identifiability', after=12)

para(doc, 'Abstract', bold=True, after=4)
para(doc, ABSTRACT, after=12)
para(doc, 'Key Points', bold=True, after=4)
for kp in KEYPOINTS:
    p = doc.add_paragraph(style='List Bullet')
    r = p.add_run(kp)
    r.font.name, r.font.size = FONT, Pt(11)
    p.paragraph_format.space_after = Pt(2)

doc.add_page_break()
para(doc, '1  Introduction', bold=True, before=0, after=6)
for kind, text in INTRO:
    para(doc, text, after=8)

for block in (PROBLEM, PROTOCOL, EXAMPLE, TRANSCRIPTOME, VEEV, DISCUSSION, LIMITS, AVAIL):
    for kind, text in block:
        if kind == 'h1':
            para(doc, text, bold=True, before=12, after=6)
        elif kind == 'h2':
            para(doc, text, bold=True, size=11, before=8, after=4)
        else:
            para(doc, text, after=8)

TABLES = [
    (TABLE1, 'Table 1  Plate-level random-effects meta-analysis across four cell subsets',
     'Note: b is the random-effects pooled slope of log HMGB1 on log1p(load), controlling '
     'for S and G2M phase scores; both the interval and p use t on k - 1 degrees of freedom, '
     'the same rule as the gene grades in Table S3, so a Wald z reading would give '
     '[-0.100, -0.015] and p = 0.008 in the first row and 0.040, 0.092 and 0.138 in rows '
     'two to four; intervals are DerSimonian-Laird, with the Hartung-Knapp '
     'adjustment giving [-0.113, -0.003] (p = 0.043), [-0.087, +0.012] (p = 0.12), '
     '[-0.308, +0.156] (p = 0.294) and [-0.155, +0.066] (p = 0.287) in row order; 15 cells '
     'per plate required. Rows are four different cell subsets and are not '
     'interchangeable; ICC = tau2/(tau2 + vw), with vw equal to 0.00134, 0.00167, 0.00082 '
     'and 0.00067 in row order.'),
    (TABLE2, 'Table 2  The threshold k80 and the minimum detectable effect',
     'Note: k80 is the smallest number of plates at which the fraction with a tau2 interval '
     'lower bound above zero reaches 80%, obtained grid by grid with 20 000 replicates per '
     'cell; only the 0.50, 0.65 and 0.87 levels are simulated. The same replicates give the '
     'MDE, read from a t interval on k - 1 degrees of freedom for the slope. Reading 0.82 at '
     'the 0.87 level makes five plates a lower bound and the MDE at that level an upper bound. '
     'The k = 3 MDE belongs to the ZIKA >=5 subset, which has three plates, and the k = 4 MDE '
     'is computed on the same 0.87 grid but belongs to the ZIKA >=1 subset, which has four. '
     'Rows are ordered by ICC.'),
    (TABLE3, 'Table 3  Plate-level grades for the expressed transcriptome',
     'Note: 21 093 DENV and 19 673 ZIKA genes detected in at least 10 cells; pooled '
     'plate-level slope at load >=5 with 15 cells per plate; p is a t test on k - 1 degrees of '
     'freedom, the correction used in Section 4.5, so a normal p would pass more genes. '
     'Grading is descriptive and I2 is a split point rather than a test of heterogeneity. For '
     'ZIKA, tau2 was truncated at zero in 61.6% of genes, so its grades rest on a truncated '
     'between-plate variance and are not directly comparable with the DENV grades.'),
]
for rows, cap, note in TABLES:
    add_table(doc, rows, cap, note)
for head, body in FIGLEGS:
    para(doc, head, bold=True, size=10, before=8, after=3)
    para(doc, body, size=9, after=8)

doc.add_page_break()
para(doc, 'References', bold=True, after=8)
for i, r in enumerate(REFS, 1):
    p = doc.add_paragraph()
    run = p.add_run('[%d] ' % i + r)
    run.font.size, run.font.name = Pt(10), FONT
    pf = p.paragraph_format
    pf.space_after = Pt(3)
    pf.left_indent = Cm(0.75)
    pf.first_line_indent = Cm(-0.75)

# endmatter after the reference list, so the body word count (everything before
# the References heading) stays comparable with the cover letter
doc.add_page_break()
para(doc, 'Conflict of interest', bold=True, after=6)
para(doc, COI, after=10)
para(doc, 'Author biographies', bold=True, after=6)
for bio in BIOS:
    para(doc, bio, size=10, after=8)

doc.save(OUT_MAIN)

ps = [p.text for p in doc.paragraphs]
i_ref = next(i for i, p in enumerate(ps) if p.strip() == 'References')
W = re.compile(r"[A-Za-z0-9][A-Za-z0-9'\u2019\-\.]*")
body_words = sum(len(W.findall(p)) for p in ps[:i_ref])
abs_words = len(W.findall(ABSTRACT))
print('MAIN saved:', os.path.getsize(OUT_MAIN), 'paras', len(ps), 'tables', len(doc.tables))
print('BODY WORDS:', body_words, '| abstract:', abs_words)

# ------------------------------------------------------------- supplementary
# S1 is read from the table the pipeline writes, so the supplement cannot drift
# from tables/v4_per_plate_appendix_rpm.tsv (script 35)
S1 = [['Virus', 'Plate', 'Time (h)', 'MOI', 'Cells n', 'Within-plate b', 'SE', '95% CI']]
_s1_path = os.path.join(ROOT, 'tables', 'v4_per_plate_appendix_rpm.tsv')
with open(_s1_path, encoding='utf-8') as fh:
    _s1_rows = list(csv.DictReader(fh, delimiter='\t'))
for r in _s1_rows:
    S1.append([
        r['virus'],
        r['plate'],
        '%g' % float(r['time']),
        '%g' % float(r['MOI']),
        '%d' % int(r['n']),
        '%+.4f' % float(r['beta']),
        '%.4f' % float(r['se']),
        '%+.4f to %+.4f' % (float(r['ci_lo']), float(r['ci_hi'])),
    ])

S2 = [['Model', 'DENV >=1 cells / plates', 'ZIKA >=1 cells / plates', 'Between-plate slope SD', 'rho'],
      ['Random intercept, 15-cell floor (counts as in Table 1)', '985 / 9', '285 / 4', 'not estimated', 'not estimated'],
      ['Random slope, 5-cell floor', '991 / 10', '294 / 5', '0.075 (DENV, 8 plates)', '-0.992 (DENV); -1.000 (ZIKA, 4 plates)']]

S3 = [['Gene', 'Plate-level b', 'Plate p', 'Grade', 'Note'],
      ['HMGB1', '-0.0576', '0.033', 'B', 'I2 = 0.71'],
      ['TRIB3', '+0.1325', '0.070', 'C', 'ER stress axis'],
      ['DDIT3', '+0.1286', '0.039', 'B', 'ER stress axis'],
      ['HERPUD1', '+0.1597', '0.030', 'B', 'ER stress axis'],
      ['ATF3', '+0.0364', '0.057', 'C', 'ER stress axis'],
      ['RELB', '+0.0175', '0.011', 'A', ''],
      ['ISG15', '-0.0396', '0.036', 'A', ''],
      ['SOCS2', '+0.0036', '0.043', 'A', ''],
      ['CXCL10', '+0.0008', '0.64', 'C', 'cluster narrative'],
      ['NFKB2', '+0.0005', '0.72', 'C', 'cluster narrative'],
      ['NFKB1', '+0.0070', '0.40', 'C', 'same-direction fraction 0.625'],
      ['NFKBIA', '+0.0350', '0.30', 'D', 'same-direction fraction 0.5']]

S4 = [['Time point (plate)', 'Cells n', 'Load > 0', 'Within-plate b', 'SE', 'p'],
      ['6 h (1001703007)', '244', '12', '-0.102', '0.413', '0.81'],
      ['12 h (1001703009)', '359', '111', '-0.129', '0.057', '0.026'],
      ['24 h (1001703011)', '288', '154', '-0.231', '0.098', '0.020'],
      ['Pooled (k = 3, n = 277)', '-', '-', '-0.185', '0.043', '0.050'],
      ['Pooled, including zero load (n = 891)', '-', '-', '-0.043', '0.017', '0.11']]

sd = Document()
setup(sd)
para(sd, 'Supplementary Tables', bold=True, size=14, after=10)
para(sd, 'One plate per condition: a protocol for deciding whether plate-level inference is '
         'identifiable in plate-based single-cell transcriptomics.', size=11, after=10)
para(sd, 'All values are on the per-million-host-transcript scale; model HMGB1 ~ log1p(load) + '
         'S + G2M unless stated. S1 per-plate slopes; S2 random intercept versus random slope; '
         'S3 plate-level grading of key genes; S4 directional check on VEEV.', size=11, after=12)

add_table(sd, S1, 'Table S1  Per-plate slopes (DENV 8 plates, ZIKA 3 plates)',
          'Note: load >=5 and 15 cells or more per plate; intervals use a t distribution with '
          'n - 4 degrees of freedom. Each row is one condition and must not be read as a '
          'replicate observation of a single contrast. Values are the contents of '
          'v4_per_plate_appendix_rpm.tsv.')
add_table(sd, S2, 'Table S2  Random intercept versus random slope',
          'Note: random parts (1 | plate) and (1 + L | plate) with the same fixed part. The '
          'random-slope model uses a 5-cell floor because a slope needs three distinct load '
          'values in a plate, so rows differ from Table 1: DENV >=1 is 991 cells on 10 plates '
          'against 985 on 9 (the 6 extra cells are on plate 607), and ZIKA is 294 on 5 and 234 '
          'on 4 against 285 on 4 and 222 on 3. ZIKA with 4 plates gave a singular fit with rho '
          'at the boundary value of -1, so slope variance cannot be read as independent '
          'heterogeneity.')
add_table(sd, S3, 'Table S3  Plate-level grading of key genes (DENV)',
          'Note: pooled plate-level slope at load >=5 with 15 cells per plate over 8 plates; '
          'criteria in Section 3.5, with p from a t test on k - 1 degrees of freedom. ZIKA is '
          'not tabulated here because with three usable plates '
          'tau2 is truncated at zero for most genes, which makes its grades less informative '
          '(Table 3). The 19.8% of Section 5 requires only that the plate-level interval '
          'exclude zero, whereas grade A + B (5.6%) additionally requires a consistent direction '
          'across plates and plate-level significance; the two must not be cited side by side. '
          'Grades are descriptive: I2 is a split point, not a test of heterogeneity.')
add_table(sd, S4, 'Table S4  Directional check on VEEV (TC-83) data (U-87 MG, GSE145815)',
          'Note: filtering as in the original study (total reads above 300 000, more than 500 '
          'genes detected); the ERCC criterion could not be applied because the public count '
          'table has no ERCC rows, and the detected-gene threshold is evaluated on that '
          'host-only feature set, the two differences giving 1 930 cells rather than 2 004. b is '
          'the within-plate slope on log1p(viral read cpm, larger of the 5-prime and 3-prime '
          'values) by least squares; pooled rows use plate as a fixed intercept with '
          'cluster-robust standard errors and a t distribution on k - 1 = 2 degrees of freedom. '
          'The 0.5, 1.5 and 4 h plates have no load-positive cells. U-87 MG is a grade IV glioma '
          'line, labelled glioblastoma in most sources and astrocytoma in others. The '
          'twelve-gene panel: TNFAIP3 +0.293 (p = 0.038), NFKBIA +0.165 (0.056), ATF3 +0.175 '
          '(0.12), DDIT3 +0.139 (0.26), TRIB3 -0.097 (0.56), HERPUD1 -0.259 (0.037), ISG15 '
          '-0.284 (0.051), RELB -0.063 (0.77), SOCS2 -0.000 (0.99), CXCL10 +0.010 (0.41), NFKB2 '
          '-0.079 (0.22), NFKB1 +0.024 (0.84).')
sd.save(OUT_SUPP)
print('SUPP saved:', os.path.getsize(OUT_SUPP), 'tables', len(sd.tables))

# --------------------------------------------------- tables as a separate file
# journals ask for tables outside the main text, with the position marked in the
# manuscript; the rows are the same objects, so the two files cannot diverge
td = Document()
setup(td)
para(td, 'Tables', bold=True, size=14, after=10)
para(td, TITLE, size=11, after=12)
for rows, cap, note in TABLES:
    add_table(td, rows, cap, note)
td.save(OUT_TABLES)
print('TABLES saved:', os.path.getsize(OUT_TABLES), 'tables', len(td.tables))
