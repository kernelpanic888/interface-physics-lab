# IPD-14 — Phase controls with amplitude preserved

| Phase treatment at 1150–1180 Hz | Weak D | Middle D | Strong D |
|---|---:|---:|---:|
| Original (reproduced in IPD-13) | 0.8028 | 0.4673 | 0.6612 |
| Same random rotation per channel at each frequency | 0.7906 | 0.4747 | 0.6608 |
| Independent rotation for each channel at each frequency | 0.5165 | 0.4897 | 0.5115 |

Surrogate means average four networks and three seeds. Independent rotations lowered D at both endpoints in every network (averaged over seeds), while middle D improved in three and fell by 0.048 in R12. Shared rotations caused much smaller changes overall. Thus endpoint recognition depends on phase structure in this band even when spectral energy is unchanged. The effect of independent rotation is consistent with between-channel phase relations carrying useful information, but rotation also alters relationships across frequencies within each waveform. The control preserves the whole-record cross spectra, not every local waveform feature. The result gives no physical resonance identification. Channel ordering remains assumed.

All per-channel Fourier amplitudes and out-of-band coefficients passed verification after reconstruction. Shared surrogates also preserved each channel's cross spectrum with the first channel at every modified bin. All 72 D aggregates agreed with their 42 retained edge ranks. No R15+ was used.
