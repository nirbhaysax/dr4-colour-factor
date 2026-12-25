# Response to review 010, round 2 (24 Dec 2026)
Changes written by Claude. Nirbhay read them on 24 Dec and sent his notes: sentences in Sects. 5.1 and 6 and the AI disclosure were reworded, and that limits were set in advance is now said once (Sect. 3.4). He had no objection to the rest. No new fit.
1. MAJOR, covariance. **Accepted.** Checked in src/c1_pf18.py, gain(): it uses the summed information matrix, not the scatter between stars. Appendix A and Sect. 5.1 now say which values use which. A calibrated version of 892 / 245 / 430 is left for the next project.
2. MINOR, Sect. 5.2. **Accepted:** peak of the preceding field given (0.90 +- 0.06); the four ratios come from the time blocks alone and their errors may be too small.
3. MINOR, Appendix A. **Accepted** for window classes, zero weighted mean, AF CCDs, clipping. Not added: the angle per CCD, the error ratios reused for the other conversions, rcond (all in the code of the data record).
4. MINOR. **Accepted:** 50, not "about 50".
5. MINOR, left out on purpose in round 1: unchanged.
