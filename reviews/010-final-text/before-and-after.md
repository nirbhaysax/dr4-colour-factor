# Every paragraph before and after the style pass of 24 Dec 2026
Small later edits (citations, credits, one merged paragraph) may be missing here: paper/full/main.tex is the text that counts.

## Abstract

### 1 BEFORE
Gaia DR4 corrects the position of each star with one fixed colour, so a star that changes colour keeps part of the colour-dependent shift. The DR4 column colour_factor_al allows users to correct for this. I tested the column with 1445 RR Lyrae stars by measuring the colour factor in 20 blocks of time. The column follows the measured changes in outline, but its size is off by different amounts at different times, and no single number repairs it (χ² = 456 and 477 for 18 degrees of freedom in Gaia's two fields of view). In a test planned before their epoch data were downloaded, 1214 Cepheids in the Magellanic Clouds showed the same mismatch (0.79 ± 0.12 and 0.75 ± 0.13 times its size in the RR Lyrae stars). The mismatch follows the colour of the stars and not their brightness. This test cannot show which step of Gaia's processing causes it, and it cannot test the mean level of the column. The column is still worth using, as it explains 46% to 74% of the variance of the changes with time, but it needs a smooth colour. Colours measured on single visits make the positions of most RR Lyrae stars fainter than G = 17 worse.

### 1 AFTER
Gaia DR4 corrects the position of each star for its colour with one fixed value, so stars that change colour keep part of the shift in their epoch astrometry. The column colour_factor_al allows users to correct for this. I tested it with 1445 RR Lyrae stars by measuring the colour factor in 20 time blocks. The column follows the measured changes in outline, but its size is off by different amounts at different times, and no single scale factor repairs it (χ² = 456 and 477 for 18 degrees of freedom in the two fields of view). In a test planned before their epoch data were downloaded, 1214 Cepheids in the Magellanic Clouds show the same mismatch (0.79 ± 0.12 and 0.75 ± 0.13 times its size in the RR Lyrae stars). The mismatch follows colour rather than brightness. Its cause is unknown, and the test is insensitive to the mean level of the column. The column explains 46% to 74% of the variance of the changes with time and should be used with a smooth colour, as single-visit colours make the positions of most RR Lyrae stars fainter than G = 17 worse.

## 1. Introduction

### 2 BEFORE
The position at which Gaia (Gaia Collaboration 2016) records a star depends slightly on the star's colour. Gaia Data Release 4 (DR4) corrects this with one fixed colour for each star, although many stars change colour (Hernández et al. 2026, Sect. 2.3). A star that changes colour therefore keeps part of the shift in its individual measurements, which DR4 publishes as epoch astrometry (Gaia Collaboration 2026). The DR4 column colour_factor_al allows users to correct for this. It gives the change in position per unit change of the effective wavenumber ν_eff, a measure of colour. This applies to the epoch astrometry of all stars that change colour, such as RR Lyrae stars, Cepheids and eclipsing binaries.

### 2 AFTER
The position at which Gaia (Gaia Collaboration 2016) records a star depends slightly on the star's colour. Gaia Data Release 4 (DR4) corrects for this with one fixed colour per star, although many stars vary in colour (Hernández et al. 2026, Sect. 2.3). Stars that change colour keep part of the shift in their epoch astrometry, which DR4 publishes (Gaia Collaboration 2026). The DR4 column colour_factor_al gives the change in along-scan position per unit change of the effective wavenumber ν_eff. It allows users to correct the epoch astrometry of variable stars such as RR Lyrae stars, Cepheids and eclipsing binaries.

### 3 BEFORE
Iorio et al. 2026 simulated this effect for RR Lyrae stars before DR4 and found that it matters in the search for companions. Fabricius et al. 2026 (Sect. 4.5) gave 312 Cepheids their own colour at every visit and obtained smaller parallax errors for most of them, which uses Gaia's colour calibration but does not test it. Ghavami 2026 found that the extra scatter of red dwarfs, whose colours do not change, follows this column, and corrected it with a factor that differs between three periods of time. Kadlec 2026 searched very red variable stars one by one for a colour effect that differs between Gaia's two fields of view and found none above 3σ.

### 3 AFTER
Iorio et al. 2026 simulated this effect for RR Lyrae stars before DR4 and found that it affects the search for companions. Fabricius et al. 2026 (Sect. 4.5) used epoch colours for 312 Cepheids and obtained smaller parallax errors for most of them, but did not test the calibration itself. Ghavami 2026 found that the excess scatter of red dwarfs, whose colours do not change, follows this column, and corrected it with a coefficient that differs between three time spans. Kadlec 2026 searched individual very red variables for a colour term that differs between Gaia's two fields of view and found none above 3σ.

### 4 BEFORE
Here I test the column with 1445 RR Lyrae stars, and with 1214 Cepheids in a test planned beforehand. The column follows the measured changes in outline, but its size is off by different amounts at different times, and both types of star show the same mismatch.

### 4 AFTER
Here I test the column with 1445 RR Lyrae stars and, in a planned test, with 1214 Cepheids. The column follows the measured changes in outline, but its size is off by different amounts at different times, and both types of star show the same mismatch.

## 2. Data and Sample

### 5 BEFORE
I selected RR Lyrae stars from Gaia DR4 with a G amplitude above 0.5 mag. Their colour changes strongly in every pulsation cycle, in under a day, and the pulsation is unrelated to when Gaia observes them, so the colour change cannot be confused with the star's parallax or motion. I took up to 250 stars, in Gaia's random order, from each of six magnitude ranges between G = 12 and 19 (divided at 13, 14.5, 16, 17 and 18), to test whether the pattern holds for faint stars as well as bright ones. I removed stars listed in DR4's non-single-star tables, as an orbit moves the star, and stars with another DR4 source within 3″, as the centre of the combined light shifts towards the variable when it brightens. The 150 stars of a pilot study, which I used to develop the method, are not included. This leaves 1445 stars. One of them turned out later to have a faint neighbour at 2.4″, but leaving it out changes the result by much less than its error.

### 5 AFTER
I selected RR Lyrae stars from Gaia DR4 with a G amplitude above 0.5 mag. Their colour changes strongly within each pulsation cycle of less than about a day, at phases unrelated to Gaia's scanning law, so the signal is not degenerate with parallax or proper motion. I took up to 250 stars in random_index order from each of six magnitude ranges between G = 12 and 19 (divided at 13, 14.5, 16, 17 and 18). I removed stars in DR4's non-single-star tables, as an orbit moves the star, and stars with another DR4 source within 3″, as the photocentre of a blend shifts when the variable brightens. The 150 stars of a pilot study, which I used to develop the method, are not included. This leaves 1445 stars. One of them was later found to have a faint neighbour at 2.4″, and excluding it changes the result by much less than its error.

### 6 BEFORE
For a second test I selected classical Cepheids in the two Magellanic Clouds with a single pulsation mode, a G amplitude above 0.4 mag and 14.5 ≤ G < 17, with the same cuts on companions and neighbours. This gives 1214 Cepheids, 646 in the Large Cloud and 568 in the Small Cloud.

### 6 AFTER
For the second test I selected single-mode classical Cepheids in the Magellanic Clouds with a G amplitude above 0.4 mag and 14.5 ≤ G < 17, with the same cuts on companions and neighbours. This gives 1214 Cepheids, 646 in the Large and 568 in the Small Magellanic Cloud.

### 7 BEFORE
I downloaded the epoch astrometry and epoch photometry of these stars from the Gaia archive (Gaia Collaboration 2016, Gaia Collaboration 2026). I kept only CCD observations that Gaia's own astrometric solution had used and that carry no problem flags, and left out gated observations. DR4 used one fixed colour for each star: its processing flags show that none of the 238,734 visits was processed with a colour measured at that visit. With epoch colours, Gaia would already have corrected the colour changes, and the column would appear too large in my test.

### 7 AFTER
I downloaded the epoch astrometry and epoch photometry from the Gaia archive. I kept only CCD observations that were used in Gaia's astrometric solution and carry no problem flags, and removed gated observations. The processing flags show that DR4 used one fixed colour per star on all 238,734 visits. With epoch colours, Gaia would already have corrected the colour changes, and the column would appear too large in my test.

## 3.1 Epoch colours

### 8 BEFORE
Colours measured on single visits are noisy, and this noise would make the measured factor too small. Gaia measures brightness much more precisely than colour, so I fitted the BP−RP colour of each star as a quadratic function of its G magnitude and read its colour at each visit from this curve. Stars with fewer than 10 usable colours were left out. I converted the colours to ν_eff with model spectra (Castelli & Kurucz 2003) and the Gaia passbands (Riello et al. 2021), using the metallicity of each star and a dust map (Schlegel et al. 1998), or one typical metallicity and reddening for each Cloud (Skowron et al. 2021) for the Cepheids. The mean ν_eff of each star was set to the standard relation of Lindegren et al. 2021.

### 8 AFTER
Single-visit colours are noisy, which biases the measured factor low. As G is measured much more precisely than BP−RP, I fitted the BP−RP colour of each star as a quadratic function of G and predicted the colour at each visit from this relation. I excluded stars with fewer than 10 usable epoch colours. I converted the colours to ν_eff with model spectra (Castelli & Kurucz 2003) and the Gaia passbands (Riello et al. 2021), using the metallicity of each star and a dust map (Schlegel et al. 1998), or one typical metallicity and reddening per Cloud (Skowron et al. 2021) for the Cepheids. The mean ν_eff of each star was set to the relation of Lindegren et al. 2021.

## 3.2 Time-resolved colour factor

### 9 BEFORE
One star is not enough for this measurement, as it has only about 2 visits per field of view and block of time. The colour factor, however, belongs to the instrument and is shared by all stars, so I fitted all stars together. The shared quantities are one factor per field of view for each of 20 equal blocks of 3.3 months, and one for each of the 7 CCD rows. Each star keeps its own position, parallax, proper motion, pseudocolour and brightness-linked shifts, as well as constant offsets and a constant colour term in each field. The weights use Gaia's errors plus an additional error per CCD observation and per visit, fitted for each star.
The mean level of the factor cannot be measured. The colour and brightness of a pulsating star change together, so a factor that is the same at all times looks like an ordinary shift linked to the star's brightness, and the star's own terms absorb it. Only the changes of the factor remain. A column that is wrong by the same amount at all times would therefore go unnoticed.
I put Gaia's column through the same fit. Otherwise it would disagree with the measurements even if it were right, because the fit removes the mean level from one curve and not from the other. All curves are shown relative to their own mean.

### 9 AFTER
A single star has only about 2 visits per field of view and time block, but the colour factor is a property of the instrument and is common to all stars. I fitted all stars together, with one shared factor per field of view for each of 20 equal time blocks of 3.3 months and for each of the 7 CCD rows. Each star has its own position, parallax, proper motion, pseudocolour, brightness-dependent shifts, constant offsets and a constant colour term per field of view. The weights combine Gaia's errors with an excess error per CCD observation and per visit, fitted for each star.
The mean level of the factor cannot be measured. As the colour and brightness of a pulsating star change together, a constant factor is degenerate with a brightness-dependent shift and is absorbed by the star's own terms. Only changes of the factor are constrained, and a constant offset in the column would go unnoticed. I put the DR4 column through the same fit, so that the mean level is removed from both curves. All curves are shown relative to their own mean.

## 3.3 Simulations and uncertainties

### 10 BEFORE
To check the method, I simulated each star eight times with its own observing times, scan angles and noise, and with colour shifts of a known size. The fit returned 0.96 (preceding) and 0.95 (following) of the signal, and I divided the measured curves by these values. The error bars come from the scatter between stars and not from Gaia's formal errors.
One check did not pass. In the preceding field the simulations do not return the input within the limit I had set beforehand (p = 0.003, 0.01 needed), while the following field passes (p = 0.015). The deviation is about half an error bar, which is too small to change the results. A second and simpler program, written separately, gives the same curves (correlation 0.99).

### 10 AFTER
I simulated each star eight times with its own observing times, scan angles and noise, and with a known colour factor. The fit recovers 0.96 (preceding) and 0.95 (following) of the signal, and I divided the measured curves by these values. The uncertainties come from the scatter between stars and not from Gaia's formal errors. One check did not pass. In the preceding field the recovered curve differs from the input by more than the limit set in advance (p = 0.003, 0.01 needed), while the following field passes (p = 0.015). The deviation is about half an error bar, too small to change the results. A separately written, simpler code gives the same curves (correlation 0.99).

## 3.4 Planned and exploratory tests

### 11 BEFORE
The first tests were written down before the data were downloaded. They looked for a single number by which to multiply the column, and it came out below 1 in both fields (0.69 ± 0.10 and 0.64 ± 0.10). This number depends on the period of time that is used, however, so it does not describe the mismatch well. That led me to measure the factor in blocks of time. The idea came after I had seen the data and was tested on the same stars, so the result for the RR Lyrae stars is exploratory.
I planned the Cepheid test to check this result on new stars. The question, the analysis and the pass marks were written down before their epoch data were downloaded, so they could not be adjusted to the outcome. Table 1 lists every test, including those that were unclear or inconclusive.

### 11 AFTER
The first tests were written before the data were downloaded and looked for a single scale factor for the column. This factor is below 1 in both fields (0.69 ± 0.10 and 0.64 ± 0.10) but depends on the time span used, so I then measured the colour factor in time blocks. This step came after I had seen the data and uses the same stars, so the RR Lyrae result is exploratory. The Cepheid test and its criteria were set before the epoch data of the Cepheids were downloaded. Table 1 lists all tests.

## 4. Results

### 12 BEFORE
In general, the measured factor rises and falls with the column (Figure 1). In early 2015 there is a large positive shift in the preceding field and a large negative shift in the following field, and both the column and the measurements show it. I tested the idea that the colour factor never changes and found χ² = 1537 and 1324 for 19 degrees of freedom, so a constant factor is ruled out.

### 12 AFTER
In general, the measured factor rises and falls with the column (Figure 1). Both show a large positive shift in the preceding field and a large negative shift in the following field in early 2015. A constant factor is ruled out (χ² = 1537 and 1324 for 19 degrees of freedom).

### 13 BEFORE
The sizes, however, do not agree. I tested whether the column matches the measurements exactly as published and got χ² = 579 and 711 for 19 degrees of freedom, so it does not. In early 2015 the measured shift is larger than the column gives (1.4 against 0.6 mas µm in the preceding field, −2.7 against −2.0 in the following field), while in 2019 the column lies above the measured factor in the preceding field (about 1.0 against 0.5). Multiplying the column by one number cannot repair this: a number that matched 2015 would put the column too high in 2019, and one that matched 2019 would leave it too low in 2015. Even the best single number gives χ² = 456 and 477 for 18 degrees of freedom.

### 13 AFTER
The sizes, however, do not agree. The column as published does not match the measurements (χ² = 579 and 711 for 19 degrees of freedom). In early 2015 the measured shift is larger than that of the column (1.4 versus 0.6 mas µm in the preceding field, −2.7 versus −2.0 in the following field), while in 2019 the column lies above the measured factor in the preceding field (about 1.0 versus 0.5). No single scale factor matches both cases, and the best one still gives χ² = 456 and 477 for 18 degrees of freedom.

### 14 BEFORE
The CCD rows show a similar picture (Figure 2). In the following field the measured factor falls overall from row 1 to row 7, as the column does, but with a gentler slope. In the preceding field it follows the column only roughly: it lies below the column in rows 2, 3 and 4, and above it in rows 6 and 7. The column as published fits badly in both fields (χ² = 228 and 770 for 6 degrees of freedom). In the following field it still does better than the assumption that all seven rows are the same (χ² = 1231), but in the preceding field it does worse (121).

### 14 AFTER
The column also differs from the measurements between the CCD rows (Figure 2, χ² = 228 and 770 for 6 degrees of freedom). In the following field the measured factor falls overall from row 1 to row 7, as the column does, but with a gentler slope. In the preceding field it lies below the column in rows 2 to 4 and above it in rows 6 and 7. A constant factor for all rows fits worse than the column in the following field (χ² = 1231) but better in the preceding field (121).

## 5.1 Colour versus brightness

### 15 BEFORE
RR Lyrae stars get bluer as they get brighter, and Gaia also corrects for brightness, with numbers that change over time (Hernández et al. 2026, Table 3, effects 6–8). A brightness effect could therefore look like this mismatch. One star cannot settle this, because its brightness and colour always change together. Many stars can, because some change colour more per magnitude than others. If brightness were the cause, all stars would shift by the same amount per magnitude. However, if colour is the cause, the stars that change colour more must shift more.
Colour wins in every group of RR Lyrae stars and in the Cepheids (Figure 3). With the same number of free values it fits the mismatch better than brightness by Δχ² = 892 for all RR Lyrae stars and by 245 for the Cepheids. Even when a brightness effect is left free in every block of time and every CCD row, the mismatch does not disappear (χ² = 460 and 403 for 19 degrees of freedom).

### 15 AFTER
RR Lyrae stars get bluer as they brighten, and DR4 also applies brightness calibrations that change with time (Hernández et al. 2026, Table 3, effects 6–8), so a residual brightness effect could mimic this mismatch. Colour and brightness are degenerate in a single star but not in the sample, as the colour change per magnitude differs between stars. With the same number of free parameters, colour fits the mismatch better than brightness in every magnitude group and in the Cepheids (Figure 3), by Δχ² = 892 for all RR Lyrae stars and 245 for the Cepheids. With a free brightness term in every time block and CCD row, the mismatch remains (χ² = 460 and 403 for 19 degrees of freedom).

## 5.2 Alternative explanations

### 16 BEFORE
Bright and faint stars show a similar mismatch. For stars with 14.5 ≤ G < 17 it is 1.33 ± 0.17 (preceding) and 0.92 ± 0.11 (following) times that of all the other RR Lyrae stars, where 1 means the same size. It is similar but not identical, because the faintest stars (G ≥ 17) agree less well in the following field.

### 16 AFTER
Bright and faint stars show a similar mismatch. For 14.5 ≤ G < 17 its size is 1.33 ± 0.17 (preceding) and 0.92 ± 0.11 (following) relative to all other RR Lyrae stars. The faintest stars (G ≥ 17) agree less well in the following field.

### 17 BEFORE
Gaia's astrometric solution also fits a second, smaller colour term (Hernández et al. 2026, Table 3, effect 5), which the column leaves out (Hambly et al. 2026, Sect. 25.3.1). This term is not big enough to explain the mismatch. If it were the only thing missing, the best average multiple of the column would be 0.98 and 0.96, but I measure 0.69 ± 0.10 and 0.64 ± 0.10. I read the size of the term from their Figure B.3, which does not show its curved parts, so those are untested.

### 17 AFTER
The astrometric solution also fits a second, smaller colour term (Hernández et al. 2026, Table 3, effect 5), which the column does not include (Hambly et al. 2026, Sect. 25.3.1). I digitised the linear part of this term from Figure B.3 of Hernández et al. 2026, using the median over the CCDs. If it were the only cause, the scale factor of the column would be 0.98 and 0.96 for the whole sample, compared with the measured 0.69 ± 0.10 and 0.64 ± 0.10.

### 18 BEFORE
Neither drifting colours nor dust can easily cause it. Gaia's colours stay within 1.4% of each star's own relation, although the short first block is less certain. The dust in front of a star and the conversion of its colour to ν_eff do not change with time in my fit. They can change the size of the mismatch, but not easily its pattern in time.

### 18 AFTER
Neither a drift of the colour scale nor reddening is a likely cause. Gaia's colours are stable to 1.4% relative to each star's own relation, although the short first block is less certain. Reddening and the colour conversion are constant for each star in my fit, so they can change the size of the mismatch but not easily its pattern in time.

### 19 BEFORE
The reddest third of the stars shows a somewhat smaller mismatch than the bluest third (0.70 ± 0.13 and 0.78 ± 0.10 times its size). By the rule I had set beforehand, however, this test is unclear.

### 19 AFTER
The quadratic parts of the term are not plotted there. They would make the mismatch depend on the mean colour of the star. The reddest third of the stars shows a somewhat smaller mismatch than the bluest third (0.70 ± 0.13 and 0.78 ± 0.10 of its size), but by the rule set in advance this test is unclear.

## 6. Cepheids

### 20 BEFORE
After I had seen the mismatch in RR Lyrae stars, I asked whether the same pattern repeats in another type of variable star, the classical Cepheids of the two Magellanic Clouds. I wrote the plan before I downloaded any of their single measurements, so that the analysis could not be shaped by what I wanted to see. A second AI model (Gemini) reviewed it. The plan also fixed what would count as “the same mismatch”. It had to lie at least three error bars above zero, to agree with 0.7 to 1.3 times the RR Lyrae mismatch within two error bars, and to follow the same pattern in time.
The Cepheids show the same mismatch (blue squares in Figure 1). Its size is 0.79 ± 0.12 (preceding) and 0.75 ± 0.13 (following) times that of the RR Lyrae stars, where 1 means the same and 0 means none. All eight control checks passed, and four ways of converting the colours gave the same answer. The column as published does not fit the Cepheids either (χ² = 217 and 249 for 18 degrees of freedom).
This is a stronger test than more RR Lyrae stars would have been. Cepheids are much more luminous, pulsate more slowly and have different atmospheres, and these ones lie in two other galaxies, so in other parts of the sky. The mismatch is therefore not something special to RR Lyrae stars.

### 20 AFTER
The Cepheids test whether the mismatch is specific to RR Lyrae stars. They are more luminous, pulsate more slowly, have different atmospheres and lie in two other galaxies. By the criteria set in advance, their mismatch had to be at least 3σ above zero, agree within 2σ with 0.7 to 1.3 times that of the RR Lyrae stars, and follow the same pattern in time (p > 0.001).
The Cepheids pass this test (blue squares in Figure 1). Their mismatch is 0.79 ± 0.12 (preceding) and 0.75 ± 0.13 (following) times that of the RR Lyrae stars. All eight control checks passed, and four colour conversions give the same result. The published column does not fit the Cepheids either (χ² = 217 and 249 for 18 degrees of freedom).

### 21 BEFORE
I made one change to the plan. No Cepheid has usable data in the first block of time, so I left that block out for all stars. I wrote this down before I saw the result, and in a test with RR Lyrae stars alone it makes almost no difference.

### 21 AFTER
Before seeing the result, I removed the first time block for all stars, as no Cepheid has usable data in it. This change to the plan makes almost no difference for the RR Lyrae stars.

### 22 BEFORE
The mismatch is the same within the limits I had set, but it is not identical. If the two patterns in time were exactly the same, differences as large as these would appear with a probability of only 0.006 and 0.009. My limit was 0.001. The mismatch in the Large Cloud and the one in the Small Cloud differ by 2.8 error bars in the following field, where my limit was 3. The test passed, but these two checks came close to their limits.

### 22 AFTER
Small differences from the RR Lyrae stars remain. The patterns in time agree with p = 0.006 and 0.009 (0.001 needed), and the mismatch differs between the Large and Small Magellanic Cloud by 2.8σ in the following field (limit 3σ). Both checks passed close to their limits.

## 7.1 Limitations and possible cause

### 23 BEFORE
This test compares observed positions with a published column. The positions are the outcome of all steps of Gaia's processing, so the test cannot identify the step that causes the mismatch. It is also insensitive to the mean level of the column and constrains only its changes.

### 23 AFTER
This test compares observed positions with a published column, so it cannot identify the processing step that causes the mismatch. It is also insensitive to the mean level of the column and does not cover red stars.

### 24 BEFORE
One possible cause is the colour dependence of the image model. The position of a star is measured by matching a template to its observed image, and in DR4 the template depends on colour in two ways. Its shift is linear in ν_eff, whereas its shape follows a curved function of ν_eff, and the two are not completely separated in the calibration (Rowell et al. 2026, Sects. 5.1.3 and 5.3). The column contains the colour dependence of this image model only (Hambly et al. 2026, Sect. 25.3.1), and it behaves like the shift alone, with a single slope for stars of all colours. A star observed at a colour other than the assumed one is therefore matched with a template of the wrong shape as well, which may displace the measured position by an amount that the column does not include. This is my interpretation and is not stated by the authors of these papers.

### 24 AFTER
One possible cause is the colour dependence of the image model. In DR4 the PSF and LSF templates change with colour in position and in shape. The shift is linear in ν_eff, the shape is not, and the two are not fully separated in the calibration (Rowell et al. 2026, Sects. 5.1.3 and 5.3). The column contains the colour dependence of this model only (Hambly et al. 2026, Sect. 25.3.1) and behaves like the shift alone, with a single slope for stars of all colours. A star observed at a colour other than the assumed one is then also fitted with the wrong template shape, which may displace the measured position by an amount that the column does not include. This is my interpretation and is not stated by the authors of these papers.

### 25 BEFORE
Constant stars that DR4 processed with a wrong colour could test this explanation. A first look at 44 such stars, for which DR4 assumed a default colour, is inconclusive. The column does not fit them either (χ² = 104 and 116 for 19 degrees of freedom, larger than in any of 40 simulated data sets), but their pattern in time does not clearly match that of the RR Lyrae stars.

### 25 AFTER
Constant stars that DR4 processed with a wrong colour could test this. A first look at 44 blue stars with the default colour is inconclusive. The column does not fit them either (χ² = 104 and 116 for 19 degrees of freedom, larger than in any of 40 simulated data sets), but their pattern in time does not clearly match that of the RR Lyrae stars.

## 7.2 Recommendations for users

### 26 BEFORE
The column is worth using. It explains 62% (preceding) and 46% (following) of the variance of the changes with time for the RR Lyrae stars, and 73% and 74% for the Cepheids.
The colour used with it matters just as much. To estimate the error that a correction leaves in the positions, I took the measured pattern as the true one (Figure 4). With a smooth colour, from the light curve or from the star's colour–magnitude relation, about 15 µas are left at every magnitude. Colours measured on single visits are too noisy for faint stars, and the correction then adds more error than it removes. For 18 ≤ G < 19 it leaves 105 µas, compared with 67 µas without any correction, and makes the positions of 84% of the stars worse. I therefore recommend a smooth colour for stars of every brightness.
The corrected positions are still not exact. The error left in a single visit is at least 0.4 (preceding) and 0.7 (following) mas µm times the change in ν_eff, which is 11 and 16 µas for a typical RR Lyrae star.
Parallaxes of bright stars are affected most, because their errors are small. Without a correction the parallax of an RR Lyrae star shifts by typically 0.9 of its error for 12 ≤ G < 13 and by 0.5 for 13 ≤ G < 14.5. The shift is larger than the error for 35% of the stars with G < 14.5. For G ≥ 16 it is typically 0.2 of the error or less. These estimates assume that the mean level of the column is right, which I could not test. If the true level were 30% lower, the first two values would be 0.7 and 0.4. I did not test red stars.

### 26 AFTER
I recommend using the column with a smooth colour, from the light curve or the colour–magnitude relation of the star. The column explains 62% (preceding) and 46% (following) of the variance of the changes with time for the RR Lyrae stars, and 73% and 74% for the Cepheids.
If the measured pattern is the true one, a correction with a smooth colour leaves a residual position error of about 15 µas at all magnitudes (Figure 4). Single-visit colours are too noisy for faint stars. For 18 ≤ G < 19 they leave 105 µas, versus 67 µas without a correction, and the positions of 84% of the stars get worse. After the correction, the error in a single visit is at least 0.4 (preceding) and 0.7 (following) mas µm times the change in ν_eff, or 11 and 16 µas for a typical RR Lyrae star.
The effect on parallaxes is largest for bright stars. Without a correction, the parallax of an RR Lyrae star shifts by typically 0.9 of its error for 12 ≤ G < 13, 0.5 for 13 ≤ G < 14.5 and 0.2 or less for G ≥ 16. The shift exceeds the error for 35% of the stars with G < 14.5. These estimates assume that the mean level of the column is right, which I could not test. If the true level were, for example, 30% lower, the parallax shifts for the two brightest ranges would be 0.7 and 0.4 of the error.

## 8. Summary

### 27 BEFORE
The DR4 colour factor follows the changes measured with RR Lyrae stars in outline, but its size is off by different amounts at different times and in different CCD rows. Cepheids showed the same mismatch in a planned test, so it is not special to one type of star, and it follows colour and not brightness. Which step of Gaia's processing causes it is unknown. More constant stars that were processed with a wrong colour could help to find out. Until then, users should apply the column with a smooth colour and allow for the error that remains.

### 27 AFTER
The DR4 colour factor follows the changes measured with RR Lyrae stars in outline, but its size is off by different amounts at different times and in different CCD rows. Cepheids show the same mismatch in a planned test, and the mismatch follows colour rather than brightness. Its cause is unknown. A larger sample of constant stars processed with a wrong colour could test whether it is linked to the image model. Until then, the column should be used with a smooth colour, and the remaining error should be taken into account.
