# What I found when I reanalysed a rat brain RNA-seq dataset (GEO GSE200401)

Atrim Das, December 2026

This is a simplified account of a piece of computational work I did on a public dataset. It covers what was already known, what I did, what came out of it and what I think could come next.

## The short version

I downloaded the raw data underpinning a published finding that the *Glp1r* gene drops when the *Creb3l1* gene is knocked down in a small region of the rat brain. I reanalysed it from scratch and three things emerged:

1. The *Glp1r* drop is very real. It's present in every animal, and it is even more statistically significant when you look at the data the way the experiment was set up.
2. The published analysis didn't take into account that each rat provided both the control and the knockdown sample. When you do the analysis that way, roughly half of the genes on the published list fail the significance threshold (the size of the change is pretty much the same in each case).
3. In each rat, the amount by which *Glp1r* fell tracked very closely with the amount of hormone-producing tissue in the knockdown sample. With whole tissue samples, I can't tell whether the neurons were each making less *Glp1r*, or whether there were simply fewer of them in the sample.

## What was already known

Vasopressin and oxytocin are produced by large neurons (the magnocellular neurons) in two small areas of the hypothalamus. One of these is the supraoptic nucleus (SON). The axons of these neurons extend down to the posterior pituitary, where the hormones are released into the blood. Vasopressin acts on the kidney to promote water retention. The genes for the two hormones are *Avp* and *Oxt*.

CREB3L1 is a transcription factor (a protein that turns other genes on). Bristol researchers showed in 2022 that it maintains the protein-synthesising and protein-folding machinery of these hormone neurons (Greenwood et al., 2022). For that paper they knocked *Creb3l1* down in the rat SON and did RNA-seq. That RNA-seq is the dataset I used.

GLP-1 is a gut hormone. GLP-1 receptor agonists (e.g. liraglutide, semaglutide) are well established for the treatment of type 2 diabetes and obesity. In 2023 the same group went back to the knockdown data and observed that *Glp1r* (the gene for the GLP-1 receptor) was also reduced when *Creb3l1* was knocked down. They went on to show that GLP-1 receptor signalling in these neurons can reduce vasopressin production and release in rats (Greenwood et al., 2023).

In 2026 they reported that a single dose of liraglutide reduced blood vasopressin and copeptin (a stable marker of vasopressin release) in healthy adults. In the rat, the pituitary response differed by sex and by the duration of treatment, and liraglutide was found to alter the signalling of the kidney water channel AQP2 (Greenwood et al., 2026).

Large trials have demonstrated that GLP-1 receptor agonists reduce cardiovascular events (Marso et al., 2016; LEADER trial), and meta-analyses of the trials have also shown a benefit for the kidney (Sattar et al., 2021; Badve et al., 2025). How the kidney benefit comes about is not clear. One possibility is that it is partly mediated via vasopressin. My work doesn't test that, but it is why the brain-kidney link is worth looking at.

## The dataset

The data are on NCBI GEO under the SuperSeries GSE200402, which has two parts: GSE200400, a ChIP-seq experiment showing where CREB3L1 binds DNA, and GSE200401, the RNA-seq I used.

The design is very simple and quite elegant. Five male rats each got two viral injections: a control virus (carrying a non-targeting shRNA) into the left SON and a virus carrying the *Creb3l1* shRNA into the right SON. Three weeks later, a small piece of brain tissue about 1 mm across was taken from each side. So each rat provides a matched pair (its own control and its own knockdown), giving ten samples in total. The rats are MG-1, MG-2, MG-4, MG-6 and MG-7.

## What I did

I did all the work in Python in Google Colab. The full steps are in the notebook, and these are the important bits.

I started from the raw counts rather than the published table. The authors had deposited two files: a table of raw read counts per gene per sample, and their own processed results. I used the raw counts for my own analysis and kept the processed file just for the gene names and as the published result to compare against.

I also had to go through the file carefully. The counts file has two header rows, one with the sample names (MG-1L, MG-1R etc.) and one with the group labels (Con1, KD1 etc.). A standard reader will treat the first row as the header, treat the second row as data, and so turn all the count columns into text. I read both header rows myself.

I constructed the experimental design from the labels in the file itself. Animal number and side come from the sample name, and condition comes from the Con/KD label. I added checks that stop the code if any animal doesn't appear exactly twice or if any of the left-side samples isn't a control. If those checks fail, anything that comes after them is of no use.

I then ran the standard test for changed genes in two ways. DESeq2 (pydeseq2 0.5.4 in Python) is the standard tool for asking which genes change between groups in RNA-seq count data. I kept the 16,368 genes with at least 10 reads in at least 5 samples and then fitted two models:

- a paired model, `~ animal + cond`, which compares the right side with the left side inside each rat;
- an unpaired model, `~ cond`, which treats all ten samples as independent.

The paired model matches the experiment as it was built. I ran the unpaired one to establish which model the authors actually used.

I also looked at each rat individually, as with just five animals the average can mask a lot. For each gene, I calculated a knockdown-to-control ratio (KD/Con) for each rat.

Next, I looked at what was in each tissue sample. As *Avp* and *Oxt* are produced almost exclusively by the magnocellular neurons, the proportion of reads from those two genes in a sample gives a rough idea of how much of that tissue the sample contained. I worked it out from the raw counts so that normalisation couldn't have created the pattern.

At the end, I ran PCA (principal component analysis) to examine the overall structure of the data and identify the main axes of variation. I also calculated correlations between the whole-genome response of each rat and that of every other rat.

## What I found

### 1. The *Glp1r* drop reproduces, and is stronger under the paired model

| Gene | log2FC paired | padj paired | log2FC unpaired | padj unpaired | log2FC published | padj published |
|---|---:|---:|---:|---:|---:|---:|
| *Glp1r* | -2.736 | 7.68e-08 | -2.436 | 1.6e-05 | -2.438 | 1.24e-05 |
| *Creb3l1* | -1.217 | 8.96e-07 | -1.174 | 1.06e-04 | -1.175 | 1.36e-04 |
| *Oxt* | -1.665 | 2.13e-03 | -1.303 | 4.28e-02 | -1.304 | 4.84e-02 |
| *Oxtr* | -1.933 | 4.07e-03 | -1.754 | 1.70e-03 | -1.755 | 1.15e-03 |
| *Avp* | -1.117 | 0.239 | -0.222 | 0.908 | -0.224 | 0.905 |
| *Avpr2* | 0.256 | 0.749 | 0.254 | 0.565 | 0.253 | 0.583 |
| *Avpr1a* | 0.193 | 0.875 | 0.148 | 0.828 | 0.147 | 0.842 |

*Wald test, knockdown vs control. log2FC is the log2 fold change: -1 means half as much, -2 a quarter. padj is the p-value after Benjamini-Hochberg correction for testing thousands of genes. n = 5 animals, 10 samples.*

*Glp1r*: log2FC = -2.74, padj = 7.68e-08 (paired model, n = 5 pairs); published value log2FC = -2.44, padj = 1.24e-05. A log2FC of -2.74 means roughly a sevenfold drop. *Glp1r* was lower on the knockdown side in all five rats, with KD/Con ratios from 0.08 to 0.57 (median 0.10).

*Creb3l1* itself fell as it should (log2FC = -1.22, padj = 8.96e-07, lower in 5 of 5 rats), so the knockdown worked. The biggest change in the whole dataset is in *Mgam*, which is also the authors' top gene: paired log2FC = -3.98, SE = 0.327, z = -12.19, p = 3.53e-34, padj = 5.77e-30. *Avp* is not significant under either model, and it does not even move the same way in every rat: in MG-4 it went up nearly threefold (KD/Con = 2.89).

![Per-animal KD/Con ratios](fig1.png)

*Figure 1. Knockdown-to-control ratio within each rat, log scale. The dashed line is no change; grey bars are the geometric mean. Creb3l1, Glp1r and Mgam fall in all five rats. Avp does not.*

### 2. The published analysis treated the ten samples as independent

My paired fold changes correlate with the published ones at Pearson r = 0.963 across the 16,255 genes in both tables. On effect sizes we agree.

The lists of significant genes differ. At padj < 0.05:

| | Significant genes | Agreement with published calls |
|---|---:|---:|
| Paired model | 1,162 | 93.6% |
| Unpaired model | 2,281 | 98.9% |
| Published | 2,112 | |

My unpaired model replicates the published list almost to a tee and returns the published *Glp1r* estimate to two decimal places. From that I conclude the published analysis was based on a condition-only model and didn't include the pairing. Of the 2,112 genes listed in the published analysis, 1,115 are also significant in the paired model and 997 (47%) are not. An additional 47 genes are significant only in the paired model.

The paired model asks whether the right-minus-left difference is consistent across the five rats (which is precisely the question the surgery was designed to answer). The large effects (*Glp1r*, *Creb3l1*, *Mgam*, *Oxt*, *Oxtr*) pass under both models. The 997 are genes whose significance is only obtained if you treat the two samples from each rat as unrelated.

### 3. The biggest source of variation is not the knockdown, and *Glp1r* tracks hormone content

PC1 (the main direction of variation) accounts for 54.7% of the variance and doesn't separate control from knockdown at all. The control scores range from -40.1 to +39.4 and the knockdown scores from -55.1 to +37.2. Knockdown is on PC2 (15.7% of the variance), and that axis cleanly separates the two groups (all five controls are positive and all five knockdowns are negative). So the knockdown is a very clear signal, but something else is driving most of the variation between the samples.

![PCA](fig2.png)

*Figure 2. PCA of the 2,000 most variable genes. Open circles are controls, filled triangles are knockdowns, numbers are rats, and grey lines join the two samples from one rat. The groups split on PC2, not PC1.*

The rats also respond quite differently. If you correlate each rat's response across the roughly 16,000 genes I looked at, MG-1 and MG-4 are very similar (r = 0.652), MG-6 and MG-7 are very similar (r = 0.763), and the two pairs go in opposite directions (r = -0.195 to -0.459). All of this is purely descriptive, with no p-values.

Then the hormone content. *Avp* and *Oxt* make up less than 1.1% of the reads in every sample, and the DESeq2 size factors are between 0.889 and 1.114, so normalisation is not causing these differences. Across the five rats, the KD/Con ratio for *Glp1r* follows the KD/Con ratio for hormone read share at Pearson r = 0.969 (n = 5).

![Glp1r against hormone share](fig3.png)

*Figure 3. Each point is a rat. Horizontal axis: how the hormone share changed between the two sides. Vertical axis: how Glp1r changed. Pearson r = 0.969, n = 5. Descriptive only.*

However, there are two limitations. The same calculation gives r = 0.988 for *Avp* and r = 0.992 for *Oxt*, but that's of course meaningless, as the hormone share is derived from those two genes. *Glp1r* isn't part of the share, which is why its correlation is the one that matters. Also, r = 0.969 is what you get on the plain ratio scale; it's 0.870 on the log scale. With five points, small things can make a big difference to a correlation.

How strongly *Creb3l1* is knocked down doesn't predict the effect on *Glp1r* (r = -0.694 between the two ratios). MG-4 had the strongest *Creb3l1* knockdown (0.28) and the weakest *Glp1r* drop (0.57). The knockdown sample from that same rat had the highest *Avp* share of any sample in the dataset (0.421% of reads), while its *Oxt* share (0.605%) was very similar to that of its own control (0.628%). I checked whether the samples could have been swapped, but *Creb3l1* is clearly reduced on the knockdown side, so that's not the case. MG-4R is not an atypical sample overall either. Its average correlation with the other nine (0.971) is in the middle of the pack (0.957 to 0.980).

### What the third finding means

There are two ways of reading it, and the data can't decide between them.

The first is sampling. Each 1 mm piece of tissue picks up a different amount of magnocellular tissue. *Glp1r* is expressed in those neurons, so the level you measure will follow how many of those neurons are in the sample, and part of the measured drop is therefore due to that.

The second is biology. The 2022 paper showed that CREB3L1 maintains the protein-handling machinery in these neurons, so knocking it down could leave the neurons struggling. Then the hormone transcripts go down and *Glp1r* goes down with them. In that reading, the change in tissue make-up is the effect itself.

Some marker genes fit the biology reading. In MG-6 and MG-7, the astrocyte marker *Gfap* is 1.99 and 1.68 times higher on the knockdown side, and the activity marker *Fos* is 3.29 and 2.43 times higher. MG-7 also lost the most hormone (share ratio 0.096). The ranking weakens this reading, though. The rat with the second-largest hormone loss is MG-1 (0.204), not MG-6 (0.452), and MG-1 shows no rise in *Gfap* (0.90) or *Fos* (0.68). MG-4, with the strongest knockdown, shows no hormone loss and no rise in either marker (*Gfap* 0.62, *Fos* 0.53).

This is the part that intrigues me. Each sample is a chunk of brain with many kinds of cells in it. If I see less *Glp1r* in a sample, I can't tell whether each neuron made less of it or whether that sample simply had fewer of the neurons that make it. Both give me the same number. To pull the two apart I'd need data where I know which cell each read came from.

## What this does not show

- Five male rats, one time point (three weeks post-injection), normal hydration. Correlations across five animals are fragile.
- shRNA knockdown is partial. It reduces *Creb3l1*; it doesn't get rid of it.
- The control virus always went into the left-hand side. Any difference between the left and right sides would look exactly the same as a knockdown effect.
- Knocking down *Creb3l1* is not the same as giving a GLP-1 drug, and a change in the RNA of a gene is not necessarily a change in hormone release.
- The deposit has no injection coordinates, no viral spread data and no histology, so I can't say why MG-4 has the extra *Avp*.
- Nothing here tests the idea that lower vasopressin contributes to the kidney benefits of GLP-1 drugs.
- The published effect sizes reproduce (r = 0.96), the published *Glp1r* result reproduces, and the large effects pass under either model. My points are about the model used for the significance calls and about what bulk tissue can resolve. They are not a claim that the paper's findings are wrong.

## Where this could go next

The most direct next step is to separate the two readings above. Some options, roughly in order of effort:

- If sections from these rats exist, counting the AVP and OXT neurons in each sample (or measuring the extent of viral spread) would show directly whether it's sampling or damage. MG-4 is by far the most informative animal to look at.
- Single-cell (or single-nucleus) RNA-seq references for the rat hypothalamus could be used to estimate the cell-type composition of each sample, and then I could test whether *Glp1r* still falls once composition is taken into account. With five pairs that would be exploratory.
- Label AVP and OXT neurons (or their nerve terminals in the posterior pituitary) with viruses that mark each population separately, then sequence the labelled cells. That would give *Glp1r* per cell type rather than per piece of tissue. The same approach could show which other gut hormone receptors these neurons carry besides GLP-1R.
- Alternating which side gets the control virus would remove the left-right confound. Including females and more than one time point would be important given the sex and duration effects reported in 2026.
- The group has also deposited proteomics data (PRIDE PXD037495 and PXD068252). Reading the RNA results next to the protein and phosphoprotein data would show whether the transcript changes carry through to the nerve terminal.

## Files

- `GSE200401_reanalysis_clean.ipynb`: the full analysis, top to bottom, with a short explanation above each step. It runs on a fresh Google Colab runtime after one restart.
- `GSE200401_reanalysis_note_Das.pdf` and `.docx`: the two-page technical note.
- `fig1.png`, `fig2.png`, `fig3.png`: the three figures.

## References

1. Greenwood et al. (2022). Transcription factor Creb3l1 maintains proteostasis in neuroendocrine cells. *Molecular Metabolism* 63. PMID 35803572. The study the dataset was generated for.
2. Greenwood MP et al. (2023). Osmoadaptive GLP-1R signalling in hypothalamic neurones inhibits antidiuretic hormone synthesis and release. *Molecular Metabolism*. doi:10.1016/j.molmet.2023.101692. The paper that mined the dataset and identified *Glp1r*.
3. Greenwood MP et al. (2026). A clinical and experimental investigation of liraglutide effects on the brain-kidney axis. *Science Advances*. doi:10.1126/sciadv.aef4951.
4. NCBI GEO SuperSeries GSE200402, with GSE200400 (ChIP-seq) and GSE200401 (RNA-seq).
5. Marso SP et al. (2016). Liraglutide and cardiovascular outcomes in type 2 diabetes (LEADER). *New England Journal of Medicine* 375:311-322.
6. Sattar N et al. (2021). Cardiovascular, mortality, and kidney outcomes with GLP-1 receptor agonists in patients with type 2 diabetes: a systematic review and meta-analysis of randomised trials. *Lancet Diabetes & Endocrinology* 9:653-662. PMID 34425083.
7. Badve SV et al. (2025; online November 2024). Effects of GLP-1 receptor agonists on kidney and cardiovascular disease outcomes: a meta-analysis of randomised controlled trials. *Lancet Diabetes & Endocrinology* 13:15-28. PMID 39608381.
