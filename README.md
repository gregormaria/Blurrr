# Blurrr

A Python script for the [Glyphs](https://glyphsapp.com) font editor.
Blurs glyph outlines, cuts them at a threshold and turns the result back into “clean” Bézier paths. Grunge optional.

By Gregor Maria Sahl

---

## Download

**[⬇ Download Blurrr (ZIP)](https://github.com/gregormaria/Blurrr/archive/refs/heads/main.zip)**

The ZIP contains two versions:

| File | For |
|---|---|
| `GMSBlurrrGlyphs3.py` | Glyphs 3 |
| `GMSBlurrrGlyphs4.py` | Glyphs 4 |

Install the file that matches your Glyphs version.

## Installation

1. Unzip.
2. In Glyphs, choose **Script → Open Scripts Folder**.
3. Copy the matching `.py` file into it.
4. Hold **Option (⌥)** and choose **Script → Reload Scripts**, or restart Glyphs.
5. **GMS Blurrr** appears in the **Script** menu.

Blurrr needs the **Python** and **Vanilla** modules. If they are missing, install them in **Window → Plugin Manager → Modules** and restart Glyphs. Glyphs 3 and Glyphs 4 each need their own Python and Vanilla installation.

## How to use

1. Type a word (e.g. *Hamburg*), select it and run **Script → GMS Blurrr**. Find your settings with the live preview.
2. Click **Apply**. Undo works per glyph. All settings are remembered for the next run and also logged in the Macro panel.
3. Select the rest of the font, run Blurrr again and click **Apply**.

**Cancel** (or closing the window) restores the original outlines.

## Controls

- **Shape**
  - **Blur** – softness of the outlines (sharp ↔ soft)
  - **Threshold** – where the blur is cut back into an outline (bold ↔ light)
- **Grunge** – rough, irregular edges (checkbox)
  - **Strength** – amount of texture (clean ↔ grungy)
  - **Grain** – size of the texture (fine ↔ rough)
  - **Shuffle** – new random variation
- **Output** – conversion back into Bézier paths
  - **Smoothness** – exact (every detail, more nodes) ↔ smooth (fewer nodes, softer curves)
  - **Grid** – resolution of the calculation: hi-res (more detail, slower) ↔ lo-res (coarser, faster)

The status line shows the progress while calculating, after that the number of glyphs and nodes.

## FYI

- Blurrr works with live preview. The more glyphs are selected, the longer each update takes. The status line shows the progress. For finding your settings, a single word is much faster than a whole font.
- Blurrr works on the current master only – repeat for each master.
- If paths are selected inside a glyph, only those are changed.
- Components are decomposed.
- Save a copy of your font before applying it to everything.

## License

MIT License – free to use, modify and share. See [LICENSE](LICENSE).

## Feedback

Bugs or ideas? Open an [issue](https://github.com/gregormaria/Blurrr/issues) or get in touch: [gregormaria@gregormaria.com](mailto:gregormaria@gregormaria.com)
