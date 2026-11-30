# Selecting a dual-site BET model

Wilkins and co-workers give two decisions for a binary mixture. First choose a pure isotherm for each component. Then decide how to pair the adsorption sites. Open **DSBET guide** in the workbench to follow both steps. The result records your fit assessments and the evidence used to choose a pairing. [Paper](https://doi.org/10.1021/acs.iecr.5c02627) · [SI, Fig. S3](https://ndownloader.figshare.com/files/60275904#page=20) · [SI, Fig. S4](https://ndownloader.figshare.com/files/60275904#page=21)

### 1. Choose the pure isotherms

For a type I isotherm, assess single-site Langmuir first. If it misses the data, try dual-site Langmuir. For type II or III, start with single-site BET, GAB or anti-Langmuir. Try dual-site BET if the single-site representation is inadequate. Inspect the fit over the range of interest and enter your assessment. The authors give no universal numerical cutoff. If the dual-site fit also fails, consider a model outside this family.

### 2. Choose a site pairing

| Accepted pure fits | Available pairings | First trial if coadsorption is near ideal | First trial if coadsorption is nonideal |
| --- | --- | --- | --- |
| Both single-site | No site assignment needed | — | — |
| Both dual-site | Perfect-positive (PP), perfect-negative (PN) | PP | PN |
| One single-site, one dual-site | PP, PN, equal-energy sites (EES) | PP | EES |

For DSBET, order each component's two sites by the difference between its first-layer and upper-layer affinity coefficients. PP pairs the higher-ranked sites together. PN pairs the higher-ranked site of one gas with the lower-ranked site of the other. EES gives the single-site component the same affinities on both sites. If the first trial disagrees with the evidence, compare the remaining eligible pairings. With unknown coadsorption behaviour, the workbench lists the alternatives and leaves the first trial open. If a mixture measurement informs a choice, reserve separate measurements to test it.

### Example with CO₂ and H₂O on F-200 alumina

The authors fitted CO₂ with dual-site Langmuir and H₂O with single-site BET. Given the observed nonideal coadsorption, the guide suggests trying EES first. Clearing that observation leaves PP, PN and EES available. For water, the EES construction retains its multilayer affinity on both sites. Numbered workflow 30 fixes that affinity to zero for the second gas. Its loading surface therefore cannot represent this F-200 fit. [Original study, Fig. 6](https://doi.org/10.1021/acs.iecr.5c02627)

```sh
mixisobench wilkins examples/wilkins/f200.json
```

The example contains the published fit choices and a qualitative observation. The command returns the selection as JSON. To reproduce a choice made in the browser, use **Download decision record** and pass that JSON file to the same command. Numerical loading predictions and the consensus use the numbered catalogue. Choosing a model with this guide adds no extra vote to the consensus.
