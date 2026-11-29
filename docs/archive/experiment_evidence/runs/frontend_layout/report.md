# Cesium responsive layout verification

Root cause: the original 901px viewport breakpoint intentionally placed Cesium
behind the sidebar at 601–900 CSS px. Browser zoom reduced the effective viewport
into that interval. The canvas filled its assigned CSS box correctly; the box
was wrong. At 700px the old Earth centre was 350px, rather than the expected
(340+700)/2 = 520px. The original stylesheet and Viewer were reproduced in a
separate test tab for the before screenshot.

The fix uses a two-column grid with a 340px sidebar allocation and the remaining
width for the globe. A container query permits overlay only below the actual
340px sidebar + 280px minimum globe budget (620 CSS px). The existing compact
mobile overlay remains. The resize observer updates canvas size, perspective
projection and rendered frame. Keeping the initial field-of-view angle along
the shorter canvas dimension avoids global-view clipping. Geographic camera
position, orientation and target were not changed.

## Actual browser checks

Chromium 138, real WebGL rendering with SwiftShader. Native browser zoom was set
with chrome.tabs.setZoom in an isolated disposable profile; recorded CSS widths
and devicePixelRatio confirm 100%, 125% and 150% browser zoom, not pinch/CSS zoom.
All 18 requested width/zoom combinations were captured on the same viewer,
including transitions between layouts. Boundary checks at 619/620/621px passed.
Additional 731x507 DPR2 and 1440x390 cases passed. Screenshots were visually
inspected, and the largest bright connected Earth silhouette in the separate
canvas was measured independently of DOM geometry. Every separate-sidebar
case has horizontal/vertical centre errors below one CSS pixel, with no clipping.
Mobile overlay screenshots retain the intended partially overlaid menu.

| Window width | Zoom | CSS width | Layout | Actual Earth centre X,Y | Expected X,Y |
|---:|---:|---:|---|---|---|
| 1440 | 100% | 1440 | grid | 889.50, 449.50 | 890.00, 450.00 |
| 1024 | 100% | 1024 | grid | 681.50, 449.50 | 682.00, 450.00 |
| 900 | 100% | 900 | grid | 619.50, 449.50 | 620.00, 450.00 |
| 800 | 100% | 800 | grid | 569.50, 449.50 | 570.00, 450.00 |
| 700 | 100% | 700 | grid | 519.50, 449.50 | 520.00, 450.00 |
| 390 | 100% | 390 | block | Overlay (visual check) | Full-width globe |
| 1440 | 125% | 1152 | grid | 745.60, 359.60 | 746.00, 360.00 |
| 1024 | 125% | 819 | grid | 579.20, 359.60 | 579.50, 360.00 |
| 900 | 125% | 720 | grid | 530.00, 359.60 | 530.00, 360.00 |
| 800 | 125% | 640 | grid | 490.00, 359.60 | 490.00, 360.00 |
| 700 | 125% | 560 | block | Overlay (visual check) | Full-width globe |
| 390 | 125% | 312 | block | Overlay (visual check) | Full-width globe |
| 1440 | 150% | 960 | grid | 650.00, 299.33 | 650.00, 300.00 |
| 1024 | 150% | 683 | grid | 511.00, 299.33 | 511.50, 300.00 |
| 900 | 150% | 600 | block | Overlay (visual check) | Full-width globe |
| 800 | 150% | 533 | block | Overlay (visual check) | Full-width globe |
| 700 | 150% | 467 | block | Overlay (visual check) | Full-width globe |
| 390 | 150% | 260 | block | Overlay (visual check) | Full-width globe |
| 731 | 100% | 731 | grid | 535.25, 253.25 | 535.50, 253.50 |
| 1440 | 100% | 1440 | grid | 889.50, 194.50 | 890.00, 195.00 |

## UI and scope

All four historical layers and a mocked existing completed interactive result
loaded. Static H disabled playback correctly. Playback visibly advanced, manual
stepping and speed controls worked, picking returned numerical values, and
rotation/zoom worked. Damping slider/input synchronised and the mocked Run
submission carried gamma=10. No actual API run was submitted, no simulation was
executed, and no scientific inputs/exports or retention code were changed.
No JavaScript page errors were observed.

`npm test`: 33 passed. `npm run build`: passed (existing bundle-size warning).
Only frontend style, Viewer projection handling and frontend README changed.

[Before at 700px](before-700.png) · [After at 700px](width-700-zoom-100.png) ·
[Full screenshot matrix](contact-sheet.png) ·
[731x507 Retina case](extra-731x507-dpr-2.png)

Raw measurements and test scripts are alongside this report. Browser-only
Playwright tooling was installed locally under this ignored audit directory;
project dependencies and lockfiles were not changed.
