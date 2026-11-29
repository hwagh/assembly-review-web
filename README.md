# Assembly Review (web)

Open a STEP file from Creo or SolidWorks and find gaps before release: interference, misalignment, tight fit, gap too large,
with limits you set. Everything runs in the browser. **The CAD file is never uploaded.**

Live page: see the repository's *About* link (GitHub Pages).

## Publish it (one time)
1. Repository **Settings → Pages → Build and deployment → Source: GitHub Actions**.
2. Push to `main`. The *Deploy site* workflow publishes `site/` at `https://<user>.github.io/<repo>/`.

Free GitHub Pages needs a **public** repository. Anyone with the link can open the page and see the code.
For a private page, use a GitHub plan that supports private Pages, or the desktop app with licensing.

## Run it locally
`cd site && python -m http.server 8000`, then open http://localhost:8000

## Features
Groups recovered from the STEP structure, per-group and joint checks, custom rules in mm or inches (save and load as a file),
waive / needs-fix with notes (saved in this browser), compare with an older revision, CSV and HTML report export.

## Limits
Mesh-based, 0.05 mm default accuracy; gaps near that value are not reliable. Only round holes and shafts are checked for misalignment.
Large assemblies are limited by the browser's memory.
