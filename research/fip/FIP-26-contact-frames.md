# FIP-26 — Does an image-only normal resolve the oblique impact?

We reused the FIP-25 incoming/outgoing velocity windows and its inbound affine correction. Only the normal estimator changed. On frames 66–68, crop x=92:149, y=90:127, threshold the grayscale image, retain large external contours, take the leftmost and rightmost exterior arcs and fit one circle per arc in corrected coordinates by geometric least squares. The two fitted centers determine the normal. This estimator uses no outgoing impulse or inbound trajectory intersection. Primary threshold 105 and arc extent 9 pixels; sensitivity thresholds 90/105/120 and extents 7/9/11. Numerical choices implement the already frozen method on known footage, not a blinded test. Resolution is limited: each disk is only about 17 pixels across.

| Frame | Corrected normal angle, degrees | Projected restitution | Across segmentation variants | Relative tangent change, radii/frame |
|---|---:|---:|---:|---:|
| 66 | −3.61 | .8432 | .8030–.8448 | .0189 |
| 67 | −8.30 | .9179 | .8748–.9222 | .0787 |
| 68 | −12.28 | .9873 | .9699–.9913 | .1291 |

FIP-25's trajectory-based estimate was .9674. For the primary frame-only estimate, the HeadOn prediction .8534 has absolute error .0645 and the elastic prediction 1 has error .0821. Their ordering reverses compared to the FIP-25 primary estimator. Frame 67 is the only merged-contour frame under the FIP-25 detector, yet the fitted primary circles leave an apparent gap of .283 mean disk radii (about 2.4 pixels). Visible bright rims need not coincide with physical edges. Exposure timing, compression and blur limit localization. Adjacent frames are timing sensitivity controls, not asserted contact frames or statistical uncertainty intervals.

Thus this recording does not settle which of the two models is closer at true physical contact. The three reported estimates use the same event, velocities and camera; there is no new empirical replication. A change in the inferred tangential impulse cannot be identified as friction from these pixels. For a discriminating measurement, obtain shorter inter-frame intervals or a separate time-of-contact sensor plus calibrated disk outlines. A suitable relative-velocity direction can flip the model ranking even when incoming/outgoing slopes are held fixed.

Protocol fef715d8. Source pinned and hashed by FIP-25. The two scripts take the source MP4 as argument. The full result JSON reproduced byte for byte. The accompanying figure displays the actual cropped pixels and fitted rims, not idealized tracks.
