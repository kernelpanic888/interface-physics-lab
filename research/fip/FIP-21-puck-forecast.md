# FIP-21 — Frozen outgoing vectors in an actual two-puck collision

Aaron Titus's Tracker workshop distributes the 33-frame film Colliding Pucks 2 (© 1997 PhysicsMedia), OSP item 12037, document 5894. Its title frame identifies two standard pucks of equal mass, 48 g. The original MP4 is retained locally, with URL, bytes and SHA-256 in source-manifest.json. [Source](https://www.compadre.org/osp/items/detail.cfm?ID=12037).

Protocol 90779d26. Only the title and inbound frames were inspected for tracking before prediction. Outer contours were fitted with ellipses; color identified each puck. Frames 4–12 (zero-based) supplied center slopes, intercepts and median radii. Intersecting the inbound separation with the sum of radii gave contact at frame 15.165 and center-line unit normal (0.671,0.742). The camera geometry is treated as Euclidean in the image plane. Frozen numerical predictions, scoring code and windows were pushed at 408ac5da before processing the outgoing frames. Velocities are pixels per frame, positive right and down.

| Puck | Incoming | Predicted after contact | Measured after contact, frames 18–24 |
|---|---|---|---|
| Blue | (7.672, 0.127) | (0.856, −7.409) | (2.227, −5.586) |
| Red | (−0.519, −6.166) | (6.297, 1.370) | (4.865, −0.339) |

Four-component RMS errors: elastic normal exchange 1.595, unchanged velocities 5.595, full vector swap 1.998. The red puck's vertical component even has the opposite sign from the elastic forecast. All 27 preset radius and fit-window variants gave elastic RMS between 1.583 and 1.608. These variants measure sensitivity, not confidence intervals.

Post-hoc diagnostics, excluded from forecast scoring: the ratio of separating to approaching relative normal speed was 0.557, versus 1 in the elastic model. Tangential changes were +0.207 and −0.084 px/frame. Change in the sum of velocity vectors was (−0.061,+0.114) px/frame. The image-plane sum of squared center speeds after/before was 0.617. This describes translation only; rotation, unobserved internal modes, friction, perspective and contact-radius bias have not been independently measured. The diagnostic ratio is estimated from the outcome and cannot be counted as its prediction. One collision distinguishes three specified forecasts, without identifying a universal contact law.

Reproduce with Python, NumPy and OpenCV (cv2): run puck_contact_audit.py on the manifest MP4, first without flags, then with --score. The two JSON receipts include the frozen forecast, extracted centers, individual velocities and sensitivity scores. Next discrimination: freeze the estimated normal restitution from this event and transfer it to an independently recorded impact of matching pucks and surface. Seek sufficient geometry for rotational tracking rather than inferring where the missing translational energy went.
