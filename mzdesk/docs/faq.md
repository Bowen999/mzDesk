# FAQ

Common questions about mzDesk, with links to the full documentation.

## General

### Do I need an account? Does it cost anything?

No account or login. mzDesk is free and open source under the MIT license. See [Licenses and Based On](/docs/licenses).

### Which languages does mzDesk support?

The interface is available in English, 中文, 日本語, Deutsch, Français and Español (switch from the sidebar footer). Documentation is in English only.

### What tools does mzDesk use?

mzDesk brings open mass spectrometry tools and libraries — including GNPS, MassBank, MetFrag, CFM-ID, MS-FINDER and BUDDY — into one interface, so you do not need to install them separately or convert files between steps. See [Licenses and Based On](/docs/licenses) for the full list.

## Inputs

### Can I upload an mzML or other raw data file?

Not for annotation. Export a peak list or spectrum from your software, then paste it or load an MGF or MSP file. The only exception is [Fragment Pattern](/docs/gnps_massql), which accepts one `.mzml`, `.mzxml` or `.mgf` file up to 20 MB.

### Which spectrum formats can I paste?

Peak lists, MGF, MSP, MassBank records, `.ms`, JSON, CSV and more — mzDesk detects the format automatically. See [Inputs and Formats](/docs/inputs#spectra).

### Can I run many spectra at once?

No. Each run processes one spectrum or one compound. If a file contains multiple spectra, only the first is used and the page warns you.

### Does it work in negative ion mode?

Yes, except for FRIGID: De Novo Structure and the FRIGID step of MS/MS Annotation support positive ions only. In Library Search, MS2DeepScore and Spec2Vec return N/A in negative mode.

### Can I convert lipid shorthand names to standard names and structures?

Yes. Enter a shorthand name such as `PC 16:0/18:1` or `PC 34:1` in [Lipid Short Name](/docs/lipid_short_name) to get LIPID+ and LIPID MAPS names plus an illustrative 2D structure and its CXSMILES. Shaded parts mark details the name does not give, such as double-bond positions or sn order.

## Results

### Why is the answer never Level 1?

Level 1 requires a reference standard measured under the same method, so mzDesk never reports it. The highest level it reports is Level 2a. See [confidence levels](/docs/reading-results#confidence-levels).

### What is the difference between Level 2a and Level 3?

Level 2a means a library hit passed every check of [the Level-2 gate](/docs/reading-results#the-level-2-gate). Level 3 is a tentative candidate: an MS-FINDER structure, or a library hit that did not pass the gate or lacks a structure.

### Why were the MS-FINDER and FRIGID steps skipped?

MS-FINDER runs only when no library hit passes the Level-2 gate. FRIGID runs only when MS-FINDER does not find a strong match, **Run FRIGID** is checked and the ion is positive. Each step note under **Steps** explains why it was skipped.

### Why is Run FRIGID off by default on mzdesk.com?

FRIGID takes about two minutes and heavy server memory, so it is off by default on the shared website. You can turn it on under **Advanced**. In the local version it is enabled automatically once installed. See [Local Version](/docs/local-version#first-use-downloads).

### Why are MassBank and GNPS the only libraries? Where is NIST?

MassBank and GNPS are open libraries. mzDesk does not include NIST or other commercial libraries.

### Can I explain MS/MS or lipid fragments online?

Yes. [Fragment Explanation](/docs/ms2_fragments) matches MS2 peaks to candidate fragment structures, and [Lipid Fragment Explanation](/docs/lipid_fragments) also marks diagnostic headgroup ions and possible acyl-chain fragments for that lipid class. Both run in the browser with no setup.

### My result differs from another program, or a page shows an error. What should I do?

Click the bug icon in the sidebar footer and describe what happened (a screenshot helps). See [Feedback](/docs/feedback). The **Based on** line at the bottom of each page lists the tools used.

### How do I save my results?

Click **Session report** in the sidebar to download a `.zip` containing a readable `report.html` and a machine-readable `report.json` with your inputs, results and tool versions. See [Session Report](/docs/session-report).

## Privacy and the local version

### Does mzdesk.com keep my data?

Inputs are processed in memory and not saved. Compound lookups are cached for 30 days and then deleted, and IP addresses are never written to disk. For data that must stay on your computer, use the local version. See [Privacy and Internet Search](/docs/privacy).

### Does the local version work offline?

Yes. Install it with one command and no administrator rights. Spectra, structures and formulas run locally on your computer; only name/ID lookups and first-time engine downloads use the internet. Turn off **Internet search** in the sidebar and mzDesk will ask before sending anything online. See [Local Version](/docs/local-version) and [Privacy and Internet Search](/docs/privacy).

### Which operating systems does the local version support?

macOS and Linux (x86_64 and arm64), and 64-bit Windows. Every component runs on Windows, though the bundled engines are newer and less tested there than on macOS and Linux. See [Local Version](/docs/local-version#install).
