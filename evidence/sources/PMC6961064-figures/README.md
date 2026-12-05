# Source figures — Vera-Avila et al., Data in Brief, DOI 10.1016/j.dib.2019.105012

Original unmodified figures downloaded from the URLs in the retained PMC6961064 HTML. The article states CC BY 4.0. Attribution: original article authors, Fig. 4, 5, 7, https://pmc.ncbi.nlm.nih.gov/articles/PMC6961064/.

- Fig. 4: https://cdn.ncbi.nlm.nih.gov/pmc/blobs/f551/6961064/21f2cb47a490/gr4.jpg
- Fig. 5: https://cdn.ncbi.nlm.nih.gov/pmc/blobs/f551/6961064/415dface0908/gr5.jpg
- Fig. 7: https://cdn.ncbi.nlm.nih.gov/pmc/blobs/f551/6961064/e3af7ad4b44b/gr7.jpg

Ideal op-amp interpretation: Fig. 4 U2B is an inverting amplifier with v1 input through R9 and R8 feedback; U2A is an inverting integrator receiving U2B output through R7. Their combined v1 coefficient in dv2/dt is positive, +R8/(R9 R7 C2), consistent with the 2021 Eq. 7b and the IPD-71 sign variant. Fig. 5 internally forms neighbor-minus-local differences then inverts their sum; Fig. 4 inverting integration thus gives a positive diffusive coupling coefficient. The graphical sum label alone omits the inversion. This is a schematic-level idealization, not a measurement of the physical circuit.

Fig. 7 depicts a network, 28 voltage traces and analog inputs AI0 through AI27, but contains no individual node-to-port correspondence. Visual audit adds support for intended acquisition architecture; it does not establish the channel mapping. Supplementary LabVIEW files remain unaudited.

## Supplement and acquisition

The publisher's original supplementary ZIP was recovered from https://ars.els-cdn.com/content/image/1-s2.0-S235234091931368X-mmc1.zip (PII S235234091931368X). ZIP CRC passes, SHA-256 f1fadb3001ff4c44a6e4e1d3788edc11fcc10a1647f21770d240e9d872969b65. Inventory contains figures and macOS metadata, no LabVIEW program or mapping table. Setup_experimento.png matches Fig. 7, Graph_DB.png has no node IDs, Degree.png gives graph node degrees rather than a physical ADC map. The remaining figures are correlation/centrality/error plots, circuit images and photograph. Channel identity remains unverified.

The source's acquisition specifications state a third-order Butterworth low-pass filter with 1500 Hz cutoff, 30 kS/s and a 16-bit ADC with ±5 V range. Filtering is a directly documented measurement transform omitted from IPD-70–82. The source does not specify the digital implementation or direction. It must be included as a candidate forward measurement model in subsequent simulation checks.
