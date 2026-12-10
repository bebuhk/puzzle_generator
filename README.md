# Laser-cut puzzle generator

Makes SVG cut files for a wooden jigsaw puzzle (default 490 × 360 mm, ~300 pieces, 5 mm MDF)
in four styles, or mixes of them.

| Style | Look |
|---|---|
| **A** – Flow | grid bent by smooth waves; combined with others it makes them "flow" |
| **B** – Organic | irregular cells with gently curved edges |
| **C** – Honeycomb | hexagon lattice |
| **D** – Ripples | concentric rings around a focal point |

Files:
- `puzzle_styles.py`: the puzzle generator (styles A–D)
- `puzzle_generator.py`: the classic grid puzzle **and the box** (`puzzle_box_5mm.svg`)

---

## 1. Install (once)

You only need [uv](https://docs.astral.sh/uv/). It reads the dependency list at the top of
`puzzle_styles.py` and installs numpy, scipy, shapely and pillow (+ HEIC support) automatically into
its own cached environment. Nothing gets installed into your system Python.

```
brew install uv
```
(`brew install` = install a package with Homebrew.) Without Homebrew:
`curl -LsSf https://astral.sh/uv/install.sh | sh`
(`curl` downloads the installer: `-L` follows redirects, `-s` silent, `-S` still shows errors, `-f` fails on
HTTP errors; `| sh` runs it.)

Then, in this folder:
```
uv run puzzle_styles.py --style A
```
`uv run` runs the script in an environment with exactly the listed dependencies. The first run takes
a few seconds to download them; later runs start immediately.

Optional shortcut: make the script directly executable once,
```
chmod +x puzzle_styles.py
```
(`chmod +x` = mark the file as executable), then just call `./puzzle_styles.py --style A`.

## 2. Make a puzzle

```
uv run puzzle_styles.py --style C+D --layout radial
```

The script writes an SVG into `puzzles_generated/YYYY-MM-DD/` (today's date), plus a
`<name>_reproduce.sh` with the exact command that made it (every option spelled out). Run that file
(`./puzzles_generated/2026-12-10/puzzle_C+D_radial_seed1_reproduce.sh`) to regenerate the same SVG
(and preview). An `--out` that includes a folder is used as given. It also prints a short check, for example:

```
puzzle_C+D_radial_seed1.svg
  pieces 294 (cells 294)  geometry OK
  tabs on ..., thinnest neck 4.50 mm
  pieces with no tab: 0, with only one tab: 1, pieces with a spot thinner than 2.7 mm: 0
```
**`geometry OK`** and **`no tab: 0`** are what matter. If you ever see `PROBLEM`, just try another `--seed`.

### Options

| Option | What it does | Default |
|---|---|---|
| `--style` | `A`, `B`, `C`, `D`, or combos joined with `+` (e.g. `B+C`, `A+C+D`) | `A` |
| `--layout` | how mixed styles share the board: `radial` (first style in the centre, last style outside), `horizontal` (left → right), `vertical` (top → bottom), `diagonal`, `blobs` (random patches) | `radial` |
| `--seed` | any number; each gives a different variant of the same design | `1` |
| `--center X Y` | focal point of rings / radial layout, as fractions of width and height (`0.5 0.5` = middle) | `0.45 0.5` |
| `--flow` | wave strength in mm (only used when `A` is in the style) | `15` |
| `--pieces` | target piece count (the result lands within a few percent) | `300` |
| `--min-neck` | thinnest allowed tab neck in mm (keep ≥ 4.5 for 5 mm MDF) | `4.5` |
| `--wobble` | edge curviness in mm (auto: 2.5 organic, 0.8 otherwise) | auto |
| `--width`, `--height` | puzzle size in mm | `490`, `360` |
| `--out` | output file name | auto |
| `--image` + picture options | see section 3 | |

`uv run puzzle_styles.py --help` lists them all.

### Recipes

```
uv run puzzle_styles.py --style A --flow 20                       # strong waves
uv run puzzle_styles.py --style D --center 0.3 0.4                # ripples centred on a focal point
uv run puzzle_styles.py --style C+B --layout radial               # crystal centre dissolving outwards
uv run puzzle_styles.py --style A+B+C --layout horizontal         # organic -> honeycomb, flowing
uv run puzzle_styles.py --style B+D --layout blobs --seed 12      # random mix
```
Tip: generate several seeds and pick the one you like, e.g. in a shell loop:
`for s in 1 2 3 4 5; do uv run puzzle_styles.py --style B+C --seed $s; done`
(`for s in ...; do ...; done` repeats the command once per number, with `$s` replaced by that number.)

## 3. Put your photo on it

```
uv run puzzle_styles.py --style A+D --image IMG_0765.heic --center 0.42 0.62 --preview
```

What happens:
- **Formats:** jpg, png, tiff and iPhone `.heic` all work.
- **Orientation:** a portrait photo gets a portrait puzzle (360 × 490 mm), a landscape photo a landscape one.
  Force it with `--orientation landscape` or `--orientation portrait`.
- **Cropping:** if the photo's proportions don't match, it is trimmed: **too tall → cut from the top,
  too wide → cut from the right.**
- **Picture:** the tone-corrected photo is embedded in the SVG as a smooth greyscale image at 254 dpi
  (10 px per mm). Darker = more burn. With `--dither floyd` it is instead converted to pure black/white
  dots here (looks "pixelated" when zoomed in; that is the dot pattern the laser burns).
- **Cut lines:** all puzzle lines and the outer frame are **pure red (#FF0000), 0.01 mm hairline**.
- `--preview` also writes a PNG with photo + red lines, to check the result without opening the SVG.

### Tuning the picture for your laser

Do test engravings on scrap, then adjust:

| Option | Effect |
|---|---|
| `--gamma 1.3` | lighter mid-tones (use when the engraving comes out too dark, the usual case on MDF); `0.8` = darker |
| `--levels 20 235` | black and white point: everything below 20 → full black, above 235 → white |
| `--contrast 1.2` / `--brightness 0.05` | classic contrast / brightness |
| `--curve "0:0,0.4:0.55,1:1"` | your own tone curve, as input:output pairs from 0 (black) to 1 (white). Use this for any measured correction from your test strips |
| `--max-dark 0.5` | darkest tone after all corrections: black becomes 50 % grey (less power / fewer dots). Use when everything above a certain power looks fully dark |
| `--blur 0.1` | gaussian smoothing in mm (less noisy dots) |
| `--sharpen 0.8` | crisper detail |
| `--dpi 254` | dot resolution; set the **same line interval in the laser software** (254 dpi = 0.1 mm) |
| `--dither floyd` | convert to black/white dots in the script instead of the laser driver |
| `--dither threshold` | hard black/white instead of dots (graphic look) |

The script prints how much of the picture is black, which helps when comparing settings.

### Test piece

`--test-window 100 80` outputs only the pieces lying completely inside a 100 × 80 mm window (your test
wood), as closed outlines, with the picture cropped to them. `--test-at 0.4 0.6` moves the window
(fractions of the board, default `--center`). `--ramp` engraves 10 grey patches (10 → 100 % dark, left
to right) below them, processed with the same tone settings, so you can see where the burn saturates.

## 4. Laser settings and order

Load the SVG into your laser software (e.g. LightBurn):
- **Picture:** greyscale (default): a dithering mode of your software (e.g. "Jarvis"/"Stucki"/"Ordered"), or
  "Grayscale"/"3D" where power follows the grey value. With `--dither floyd`: "Pass-through"
  (or "Threshold"), because the image is already dithered.
  Line interval = 25.4 / dpi mm (0.1 mm at 254 dpi). Power and speed tuned for engraving.
- **Red lines:** cut, power and speed tuned to cut through 5 mm MDF.

Order:
1. **Engrave** the picture.
2. **Cut** the puzzle lines.
3. **Cut** the outer frame **last** (it's the last group in the file; in LightBurn, turn on
   "order by group" / "cut inner shapes first"), so the pieces don't shift.

The file is the puzzle plus a 5 mm margin (500 × 370 or 370 × 500 mm).

## 5. Box

Use `puzzle_generator.py` (edit the parameters at the top, then `uv run puzzle_generator.py`).
It writes `puzzle_box_5mm.svg`: a finger-joint box (inside 210 × 150 × 80 mm) plus a lid with a
locating frame, all on one 490 × 360 sheet. Measure your MDF and set `T` (thickness) and `KERF`
(laser kerf) before cutting. Glue the box with wood glue. For the lid, press the frame strips into the box
opening, put glue on top, then press the lid plate on centred.

## Troubleshooting

- **`PROBLEM` or pieces with no tab** → try another `--seed`.
- **Honeycomb pieces too small / few tabs** → lower `--pieces` (e.g. 260).
- **Tabs feel fragile** → raise `--min-neck` to 5.
- **Pieces too loose / too tight after cutting** → that's kerf; the puzzle has no kerf compensation on purpose (pieces should slide). For tighter fit, use a thinner kerf (focus, power) rather than changing the file.


## bene notes

```bash
uv run puzzle_styles.py --style A+D --image IMG_0765.heic --center 0.42 0.62 --preview
```


run this for a 49x36 cm 300 pieces puzzle (only tiles, no image) 
```bash
uv run puzzle_styles.py --style A+D --layout radial --pieces 300 --seed 1 --width 490.0 --height 360.0 --flow 15.0 --min-neck 4.5 --center 0.42 0.62 --orientation portrait --dpi 254.0 --gamma 1.0 --contrast 1.0 --brightness 0.0 --levels 0 255 --max-dark 1.0 --blur 0.0 --sharpen 0.0 --dither none --preview --out puzzles_generated/2026-12-10/puzzle_A+D_single_seed1.svg
```
or shorter
```bash
uv run puzzle_styles.py --style A+D --center 0.42 0.62 --orientation portrait --preview
```

