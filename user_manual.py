"""The in-app user manual (Help ▸ User manual…, F1).

Kept out of the GUI module so it can be read, edited and tested on its own.
``SECTIONS`` is a list of ``(title, body)``.  Body markup, rendered by
``sequence_analyzer.LimoncelloAnalyzerApp.show_help``:

* plain lines wrap; a line starting with ``• `` is a bullet;
* ``**text**`` is bold;
* lines between two ``````` lines are shown as-is in a fixed-width
  font (tables, formulas).

Menu paths are written ``Menu ▸ Item`` with the item's exact label, so
``tests/test_user_manual.py`` can check every one of them against the real
menus.  Dialog paths use ``→`` instead.
"""

TITLE = "Limoncello CE Analyzer — user manual"

SECTIONS = [
    ("Start here", """\
Limoncello shows capillary-electrophoresis traces (.rsd, .scf, ABI .ab1/.fsa — up to five dyes, e.g. LIZ on Ch5 — and text/CSV exports) and does three different jobs with them. They are kept apart on purpose — pick the one that matches your run:

• **Base calling** — read the DNA sequence from a sequencing run. → Quick start: base calling.
• **Genotyping (CTCE)** — call genotypes from duplex peaks against an internal standard, by clicking peaks or automatically for a whole plate. → Quick start: genotyping.
• **Fragment-length sizing** — give peaks a length in bp against a real size ladder. Never for CTCE runs. → Quick start: fragment sizing.

The window:
```
 ┌ menus: File  View  Base calling  Manual genotyping  Auto genotyping  Fragment analysis  Comments  Help
 ├ channel bar: Ch1..Ch4 (Ch5 on five-dye runs) · µA · Time (min) · ▶ Tour + interval · Align · Plate map · Colours
 ├ view bar: Graphs · wells shown · Zoom · Scans · Y scale · Fit Y · Overlay · Align · Plate · Reset
 ├ (while picking) a coloured banner: what the mouse does now · Exit
 │ Data folders │
 │ Samples list │     graphs (one per well, stacked)
 │ Sort, Jump   │
 │              ├──── drag this divider ────
 │              │     table: genotypes / picked peaks / called sequence
 └ status line
```
Fluorescence is shown in volts (V); the instrument current in µA.

New here? Open a folder (File ▸ Add data folder…, or drag it from the file manager onto the window), click a well in the Samples list, and roll the mouse wheel over the graph to zoom."""),

    ("Quick start: viewing traces", """\
1. File ▸ Add data folder… and choose a run folder — or a parent folder holding a whole project. Its runs appear under Data folders; double-click a run (or select several and press Enter / ▼ List files) to list its files under Samples / files. The folder window opens beside the main window, which keeps working while it is open; pressing Ctrl+O again does not open a second one, and Quit closes it too. You can also drag run folders (or a folder of runs) from the file manager and drop them anywhere on the window; a dropped trace file adds the run folder it is in. Drag and drop needs tkdnd: sudo apt install tkdnd (Linux), or pip install tkinterdnd2 (any system); without it the terminal says why it is off.
2. Click a well. Ctrl-click or Shift-click to select several, then set **Graphs** in the view bar to how many to stack (1–12).
3. Zoom with the mouse wheel on the graph; drag to zoom to a range; double-click to reset. (All gestures: Moving around the graphs.)
4. Page through the plate with ↓ / ↑ (or ← / →, PgDn / PgUp). The view bar shows which wells are on screen, e.g. “A01–A04 · 4 of 96 files”.
5. To compare two runs of the same plate: tick **Overlay runs**. Each graph then shows one well with every run of it on top — Run01 solid, Run02 dashed, Run03 dotted.
6. **▦ Plate map** (or View ▸ Plate map, Ctrl+P) opens the plate map in the left panel: the run as a 96-well plate coloured by genotype; click a well, a row letter or a column number to show those wells."""),

    ("Quick start: base calling", """\
1. Load the sequencing run and select the wells.
2. Base calling ▸ Base-call selected wells (or Base-call all wells in the list). The default caller, Accuracy, suits MegaBACE 1000 runs.
3. The letters appear on the peaks (View ▸ Base-caller trace (its peaks and letters)) and the sequence in the table under the graphs — use **Show sequence** there if the genotyping table is showing.
4. File ▸ Export sequence (FASTA)… writes the reads for BLAST.
• Dye order: sequencing runs declare it in their own files, and that is used automatically (Comments ▸ Run info… shows it). For a run that declares none, the general setting applies (⚙ Base-call settings… → Dye / channel → Base order (instrument); DYEnamic runs are TGCA, ET-primer runs ACTG); Comments ▸ Dye order of this run… overrides it for one run.
• Called a fragment run by mistake? Base calling ▸ Remove base calls removes the letters; the data files are never changed."""),

    ("Quick start: genotyping (CTCE)", """\
Every CTCE well carries an internal standard: four peaks of ONE fragment — two homoduplexes and two heteroduplexes (see Manual genotyping: the internal standard). Genotypes are read from the sample's duplex peaks relative to it.

Automatic, for a whole plate:
1. Check Auto genotyping ▸ Channel roles (standard / sample)… — which channel carries the standard and which the sample (the T9 kit: Ch3 standard, Ch2 sample).
2. Mark the standard by hand in **3–5 wells spread across the plate** (different columns; the standard's spacing drifts across a plate): Manual genotyping ▸ Manual peak picking…, click the four standard peaks in each, then Manual genotyping ▸ Mark peaks as standard….
3. Auto genotyping ▸ Semi-automatic standard… learns the plate's standard from your marks and places it in the other wells.
4. Auto genotyping ▸ Auto-genotype sample window… calls every well. Results go to the table under the graphs, with a reason for every no-call.
5. Auto genotyping ▸ Review queue… (Ctrl+R) takes you through the wells worth a look (no-calls, flagged wells, new alleles) one by one: J / K next / previous, 1 / 2 / H / N set the call, Enter accepts it. Or double-click a call or genotype to correct it. Auto genotyping ▸ Save genotyping table… (Ctrl+S) saves the table; calls and corrections are also kept in the library/ folder.

With a template assay (REV3L #668 / #672) or the plate's own vote, no marks are needed:
1. Auto genotyping ▸ Genotype plate (SNP engine)… (Ctrl+G): pick the runs, the assay and, if needed, the channels.
2. The table gets a genotype column in allele numbers (1, 2, 1/2, and alleles past 2 such as 2/4); the plate map, the plate overlay and Save show the same answer. When the assay's bases are set (Auto genotyping ▸ Assay alleles (bases of Homo1 / Homo2)…), the bases column shows the same genotype in bases (G/A).
3. **Guide it with your marks** when the standard is unusual: a standard made from a pool, from a mutant sample, or from three or more variants mixed has bands of unequal height, which the plate vote does not accept. Mark the standard in a few wells (Manual genotyping ▸ Mark peaks as standard…, names HOM1, HOM2, HET1, HET2; HOM1, HOM2, HET when the heteroduplexes merge) and genotype again: the marked wells keep your bands, and the marks give the standard's channel, its spacing and how much each gap varies between capillaries (the edge columns often differ most). The plate note then says "from your marks in N wells". The same marks guide the CTCE review's pattern mode.
4. **Checks on every well:** a homoduplex between Homo2 and the heteroduplexes is flagged "possible new allele" (its place on the standard's span and its height against the well's own homoduplex); the call is not changed, because such peaks are often single-stranded DNA. A well whose sample's main peak lies on none of the standard's bands, while the bands read under a quarter of it, is a no call, "standard misplaced in this well?": the standard was placed wrongly there and the calls would be read off noise.
5. In the ESD view of a genotyped run, rings mark only what the engine measured: the standard's bands and the sample at those places.

By hand: Manual genotyping ▸ Manual peak picking…, click each peak, then Manual genotyping ▸ Save peaks table…. Manual genotyping ▸ Peak area by drag… lets you draw the baseline yourself."""),

    ("Quick start: CTCE review (for testers)", """\
The CTCE review scores a whole plate for mutations, well by well, and lets you confirm or correct each call. It is new: please test it on plates you know, and send back what it got wrong.
1. Install: Python 3 with numpy, scipy, matplotlib and pillow (pip install -r requirements.txt; on Ubuntu/Debian also sudo apt install python3-tk). Start the program with python3 sequence_analyzer.py.
2. File ▸ Add data folder… and pick the run folder (the .rsd files of a MegaBACE run). Select the run under Data folders.
3. **Mark the internal standard in a few wells** before reviewing (Manual genotyping ▸ Manual peak picking…, click the standard's peaks in the standard channel, then Manual genotyping ▸ Mark peaks as standard…). It asks the role of each peak, filled in (H H X X for four bands): press Enter for an ordinary standard, in 3–5 wells across the plate. A standard of more than two alleles (more than four bands, e.g. three homoduplexes and four heteroduplexes): pick all its peaks in one or two wells and type the roles in scan order (H homoduplex, X heteroduplex: H H H X X X X). Without marks the program guesses the standard, and on a standard of more than four bands the guess is wrong; the info panel then says "Check: … the standard is not marked".
4. Auto genotyping ▸ CTCE review (mutation engine)… opens the run: the plate map on the left, the well's trace on the right, the call, the mutant fraction and the notes (alleles, variants, detection floors) in the info panel.
5. For each well: **Enter** if the call and peaks are right; **A** to add a missing peak (the well's peaks stay in), **R** to remove one or a few wrong peaks, **W** to start the well from no peaks; then Enter saves it. **B** no product, **U** can't tell. A note can be typed for each well.
6. **Save table…** writes the calls, fractions and your verdicts as CSV.
What to send back: the saved table, the run's file in the library folder beside the program (library/<run name>.json: your marks and verdicts), and a line on what was wrong (which wells, what you expected). The data files are never changed by the program.
Known limits of this version: it is built and tested on MegaBACE 1000 CTCE runs (sample in Ch2 FAM, internal standard in Ch3/Ch4); other instruments are untested. A standard of more than two alleles must be marked. Detection floors are measured on each plate from its own background, so a plate of few wells (under about a dozen with product) has rough floors. The mutant fraction is from peak heights in pattern mode, as the hand-scored keys were made."""),

    ("Quick start: fragment sizing", """\
Only for runs with a real multi-fragment size ladder in its own channel.
1. Select the wells.
2. Fragment analysis ▸ Size selected wells….
3. Pick the ladder — "Automatic" (recommended) finds the kit and its channel in each run; or name the kit you used (Manage ladders… adds or imports one) — its channel, the sample channels (all but the ladder's, or one) and the dye-overlap correction, and press Size. The dialog remembers your last choice. If you know the kit, naming it is the safest choice on a damaged or test run.
4. The table (CSV/JSON) lists every ladder band (scan, height, predicted bp) and every sized peak (channel, dye, scan, size, height, width, area, S/N, quality 0–100, flags). The sizes are also labelled on the traces.
5. Read the quality before trusting a length: rows from a well whose ladder did not fit carry ladder_ok = False, and a channel without a ladder gives a warning and no lengths.
6. **Guide it with your marks** when the ladder is hard to find (junk taller than the bands, a damaged run) or home-made: in a well or two, pick some ladder peaks with Manual peak picking, then Fragment analysis ▸ Mark picked peaks as ladder bands… and give their lengths, smallest first. Size again: the marked wells keep your bands and the rest of the ladder is grown out from them, the other wells are guided by where your marked wells have their bands, the channel is the one you marked on, and the kit is one whose bands include your lengths. When no kit has them, your marked lengths are the ladder. The note says "ladder bands as you marked them".
Do NOT size CTCE runs this way: their internal standard is four conformers of one fragment, not a ladder — see Fragment-length sizing."""),

    ("Data folders and the samples list", """\
Data folders (top left)
• Every run found under an added folder is listed here, but its files are not in the Samples list until you open the run: double-click it, or Ctrl/Shift-click several and press Enter or ▼ List files. Opened runs are ticked (✓) and each gets its own pale colour, and its files in the Samples list get the same colour, so you can see which run a file is from (the text colour still shows the file type). Double-click a run again to take its files out.
• **Reopened at the next start.** Data folders, the runs you opened (✓), the files you hid and the well on screen are saved each time they change, so they come back when Limoncello starts again — also after a crash or a power cut. A folder that is not there at start (a disk not mounted) is named in the status line and kept for the next start. File ▸ Clear folders… starts the next session empty too; untick File ▸ Reopen last folders at start to always start empty. Folders given on the command line (--folder) are opened instead of the saved ones. Picked peaks and measured areas are not part of it: save them (Manual genotyping ▸ Save peaks table…).
• Work on a large project a few runs at a time: open Run01 and Run02, do the work, then the broom (Clear list) and open the next pair.
• ⊕ Add… (under Data folders) adds a folder, like File ▸ Add data folder…; – Remove run takes the selected runs out of Data folders; File ▸ Clear folders… empties both lists (it asks first).

Samples / files
• Each line is one trace, shown as run/file. Click to plot; Ctrl/Shift-click to plot several; Ctrl+A selects them all.
• The broom (Clear list) empties the list — the runs stay in Data folders. Hide selected (Delete key) hides single wells.
• **Sort** (the box above the list, or View ▸ Sort files):
```
  Well, row order       A01, A02 … A12, B01 …   runs of one well next to each other
  Well, column order    A01, B01 … H01, A02 …   column by column
  File name             alphabetical
  Run, then file        run by run
```
• **Jump/well** filters the list by well, file or run name as you type.
• Hide selected (or the Delete key) hides the selected files from the list; Show hidden brings them back (the count is shown beside Samples / files).
• ▶ Tour (top bar, next to Align) starts the auto-tour, which pages through the list every so many seconds (the box beside it); the button turns into ■ Stop while it runs, and Space starts and stops it too. View ▸ Tour interval sets common speeds.
• Rest the pointer on any button for a moment to see what it does."""),

    ("Moving around the graphs", """\
On the graphs
```
  wheel                 zoom in/out across, around the mouse pointer
  Ctrl + wheel          zoom the height
  Shift + wheel         pan left / right
  drag                  zoom to the dragged range (flat drag: across only;
                        a box: across and height)
  Ctrl + drag           the same while picking peaks or measuring areas
                        (there the plain left button is the tool)
  middle-button drag    pan
  double-click, Home    reset the view
  Backspace             back to the view before (Shift+Backspace: forward);
                        the mouse's back / forward buttons do the same
  right-click           the graph menu: zoom back / forward / in here,
                        reset, copy the scan and height, reset this graph's
                        alignment, save the image; while picking also Pick
                        the peak here and Remove the pick here
```
Zoom back remembers the last 50 views (a run of wheel steps or one drag of a scroll bar is one step); it keeps the scans, so it also works after paging to other wells. Right-click on a scroll bar still resets the view.
The view bar
• **Graphs** — how many graphs to stack (1–12), remembered between sessions. The first selected file is shown first; graphs beyond the selection show the next files in the list, so raising Graphs adds the next file in line. Ctrl-click, Shift-click or Ctrl+A to choose which files are shown together. Beside it: which wells are on screen; in red when more are selected than fit.
• **Zoom − / +** and **Scans from – to**: type a scan range and press Enter. The boxes always show the scans on screen.
• **Y scale**: **Shared** — one height scale for all graphs, to compare wells. **Each graph** — every graph scaled to its own peaks, so a weak well is not flattened by a strong one.
• **Fit Y to view** — the height follows the scans on screen, so zooming into a region also scales up to its peaks.
• **Baseline** — baseline correction on/off: the slow background (broader than the window, View → Baseline window…, 101 scans by default) is taken off every trace shown. A peak-area drag then measures the corrected trace too, and drags already made are measured again; the saved areas say which (baseline_correction column). The background depends only on the window, not on where a drag starts or stops — a more objective area.
• **Smooth ▾** — smoothing of the traces shown, before the baseline is taken off. The tick turns it on; ▾ (or View → Smoothing method) picks the method — Savitzky-Golay (keeps peak heights and widths; the default), Moving average, Gaussian or Median (removes spikes) — and the window, 3–31 scans (7 by default). Picking a method or window turns smoothing on. Drags measure the smoothed trace and are measured again; base calling and genotyping always read the unsmoothed trace. Remembered between sessions.
• **Overlay runs** — one graph per well with every run of that plate on top (Run01 solid, Run02 dashed, Run03 dotted, Run04 dash-dot). Runs of one plate are folders whose names differ only by a trailing RunNN. ↓ / ↑ then page whole wells.
• **▦ Plate** — the plate map (see View menu).
• **⟲ Reset view** — back to the whole trace.

The scroll bars still work: the bottom bar pans across, the right bar up and down; the wheel over a bar zooms that direction; double-click a bar to reset it. All graphs always move together.
X numbers appear under the bottom graph only; tick **Time (min)** to read minutes:seconds instead of scans (1.75 scans per second).

The table under the graphs (genotypes, picked peaks or the called sequence) sits on a divider you can drag. It disappears when the wells on screen have nothing for it; View ▸ Always show table under graphs keeps it.

Aligning graphs
Slide one graph left or right so a feature lines up with the same feature in the others — e.g. two runs of a plate, or wells that ran slightly faster. The data never moves: each graph keeps its true scan numbers (picks, tables and marks are unaffected); only which scans it shows is shifted.
• **Shift + drag** on a graph slides that graph, live.
• **Alt + ← / →** moves the graph under the mouse one scan; **Alt + Shift + ← / →** ten. **Alt + Home** resets it.
• **⇄ Align** (view bar) or View ▸ Alignment:
```
  Align shown graphs to the top one (scans in view)
        lines up what is in view by cross-correlation — zoom onto the
        feature you want aligned first (e.g. the standard's bands);
        with Overlay runs it also aligns each run onto its graph's first
  Align on internal standard
        maps each well's marked IS bands onto the top marked well's:
        offset, plus stretch when 3 or more bands agree
  Reset this graph (Alt+Home) / Reset all alignments
```
• A shifted graph says so in its label, e.g. “⇄ +23 scans” (and “×1.004” when stretched). The tick numbers and the Scans boxes are the bottom graph's own scans. Alignments are saved in the library/ folder per run and well and come back when the plate is opened again; a reset removes them."""),

    ("View menu", """\
Plot styles
```
  Raw traces                     the detector signal as recorded
  Processed traces (colour-separated)  the four dye channels
  Base-caller trace (its peaks and letters)
                                 the caller's own processed trace (colour-
                                 separated, sharpened, normalised), a ring on
                                 every called peak and its letter -- like a
                                 MegaBACE .esd picture, made by Limoncello
  Sequencing trace (ESD peaks)   the base caller's picture: a ring on every
                                 called peak, in its base's colour; a het is
                                 two rings at one scan
  Wrap (one well, N rows)        one long trace over N rows (View ▸ Wrap rows)
```
On/off
• View ▸ Show base letters on peaks, View ▸ Show quality numbers (zoomed), View ▸ Show quality profile (0-100) (a green quality line, off by default), View ▸ Show instrument current (µA) (also the µA tick in the channel bar).
• View ▸ Y scale (Shared by all graphs / Each graph its own), View ▸ Fit Y to view, View ▸ Overlay runs of the same well, View ▸ Baseline correction, View ▸ Smoothing and View ▸ Smoothing method, View ▸ Always show table under graphs — as in the view bar (Moving around the graphs). View ▸ Baseline window… sets the baseline's window in scans.
• View ▸ Photo behind the empty view — a photo fills the graph area while no well is shown (on by default; untick for a plain background). It is chosen at random from the Background* / BG* pictures beside the program.
• View ▸ Zoom back / View ▸ Zoom forward (Backspace / Shift+Backspace), View ▸ Full screen (F11; Esc leaves it), View ▸ Text size (Larger, Smaller, Normal size, or 9–18 pt; one size for every window, never below 9 pt).
• View ▸ Channels shows or hides each channel, named by the base it carries in the run's dye order — the same switches as Ch1–Ch4 in the channel bar.

Plate overlay
• View ▸ Plate overlay (aligned on standard)… — every well of a run in one graph, each put on the plate's common time axis through the internal-standard bands the SNP engine placed in it, and coloured by the call in the genotyping table (your corrections included): hom1 blue, hom2 orange, het green, no-call grey, a new allele (“2/4”) purple. A well that sits apart from its group — a wrong call, a misplaced standard, an odd product — stands out at once; click its trace to show that well in the main window.
• **Run** picks the run; **Channel** shows the Sample or the Standard; **Alignment**: Piecewise through the bands (the default), Shift + stretch (affine), Sum of band times (2005 CEQ), or Not aligned (as recorded). The mouse works as on the main graphs (wheel, Ctrl+wheel, Shift+wheel, double-click). A run with no standard found shows nothing; genotype it first (Auto genotyping ▸ Genotype plate (SNP engine)…).

Plate map
• View ▸ Plate map (Ctrl+P, or ▦ Plate map in the channel bar) opens the plate map in the left panel, between Data folders and Samples; it stays open after a restart until you close it. It draws one run as a plate — 96 wells, or 384 when the run has wells beyond H or 12 — each coloured by its genotype: 1 blue, 2 orange, 1/2 green, a new allele purple with its genotype (“2/4”), no-call grey “–”, white = not scored yet, light grey = no file. Wells on screen have a red outline; a black corner marks a well you corrected, a red dot a flagged well.
• Click a well to show it; Ctrl-click adds or removes one; click a row letter or a column number to show that whole row or column (Graphs is raised to fit). With Overlay runs on, a click shows that well in every run of the plate.
• It follows the run on screen and every new call; the box at its top picks another run.

Channels and colours
• The channel bar ticks Ch1–Ch4 in the run's physical order, each labelled with the base it carries in the run on screen (runs can differ — see Base calling menu). Hiding a channel hides it everywhere, including from picking and area measurement.
• View ▸ Trace colours (or the box at the right of the channel bar) chooses a colour scheme:
```
  Classic                    MegaBACE look, colour per BASE:
                             A green · C blue · T red · G black
  Seq DYEnamic (T·G·C·A)     the same colours for a DYEnamic run
  Seq ET primer (A·C·T·G)    the same colours for an ET-primer run
  Genotyping (R·B·Blk·G)     colour per CHANNEL: Ch1 red · Ch2 blue ·
                             Ch3 black · Ch4 green
  Genotyping (G·B·R·Blk)     green · blue · red · black on Ch1–4
  Chromas, High-contrast, Monochrome
```
Paging
• View ▸ Page forward / View ▸ Page backward step through the list (↓ / ↑); View ▸ Start/stop auto-tour plays it. View ▸ Reset view (X & Y) and View ▸ Redraw do what they say."""),

    ("Base calling menu", """\
• Base calling ▸ Base-call selected wells — calls the wells on screen.
• Base calling ▸ Base-call all wells in the list — calls every listed file (asks first above 96).
• Base calling ▸ ⚙ Base-call settings… — the caller and its tuning; **Apply + redraw** re-runs the shown wells, **Base-call selected wells with these** calls with the new settings.

Dye order — which base each channel carries — is decided per run:
1. an order chosen for that run (Comments ▸ Dye order of this run…);
2. otherwise the order the run's files declare (sequencing .rsd files do; genotyping runs leave it out);
3. otherwise the general setting: ⚙ Base-call settings… → Dye / channel → Base order (instrument). MegaBACE default ACTG; DYEnamic runs TGCA.
Comments ▸ Run info… says which of the three applies to the well on screen.
• Base calling ▸ Sequencing trace (ESD peaks) / Base calling ▸ Processed traces (colour-separated) — the two plot styles, so a call and its picture sit together.
• Base calling ▸ QC report of selected wells… — read length, mean quality and pass / fail per well, as an HTML report (opens in the browser) or a CSV / JSON table; wells not yet called are called first.
• Base calling ▸ Remove base calls — removes letters, peak marks and the quality line (e.g. after calling fragment data by mistake). Data files are never changed.

Callers
```
  Accuracy (recommended)       fewest errors: the read is trimmed where the
                               quality drops
  Length                       longer reads (≥ 95 % identity), more errors
                               near the end
  Length, gentler sharpening   as Length, milder sharpening mid-read
  Quick look (no processing)   tallest channel at each peak; for a first
                               look, not for results
  MegaBACE 4000 runs use the same callers (no MB4000 colour matrix yet).
  Saved settings with the old names (mb1000_accuracy, pos_bonus07, …) load
  as the matching caller. "Quality" is the called peak's height scaled
  0–100, not an error probability.
```"""),

    ("Manual genotyping menu", """\
Two click modes share the main window — the same graphs, zoom, channels and paging; only the left mouse button changes meaning and the table under the graphs becomes the picks table. A coloured banner above the graphs says which mode is on (amber: peak picking, blue: area by drag) and what the mouse does. Leave with **Esc**, the banner's **Exit** button, Manual genotyping ▸ Exit peak picking, or by choosing the mode again.

• Manual genotyping ▸ Manual peak picking… — click a peak (or beside it): it is found, shaded and logged with scan, channel, height and area. Hovering shows a crosshair and a readout of the nearest peak.
• Manual genotyping ▸ Peak area by drag… — hold the left button and drag between two points: the straight line between them is the baseline and the area above it is measured, exactly as drawn. For crowded or odd-shaped peaks. The channel measured is the one with the largest area in the span among the channels switched on — untick the standard's channel to measure only the sample.
• Manual genotyping ▸ Mark peaks as standard… — marks the internal standard in every well you picked peaks in. The standard is read from the peaks you picked on the standard channel set in Auto genotyping ▸ Channel roles (standard / sample)…, so sample peaks picked in the same wells are left out (only with no picks on that channel is the channel of your last pick taken). One dialog asks the role of each peak in scan order, H homoduplex or X heteroduplex, filled in with an ordinary standard's (H H X X: HOM1, HOM2, HET1, HET2; three peaks H X X) or with the roles already marked on this run; Enter accepts, and you type only for a standard of more alleles (H H H X X X X). No length is asked: the bands are one fragment, told apart by melting, and lengths in bp belong to fragment sizing against a ladder. Marks are saved to library/ and seed auto genotyping.
• Manual genotyping ▸ Mark standard in shown wells (also the button in the picking banner) — places the standard in every well on screen from the shape learned by Semi-automatic standard…; wells with picks but no mark are marked from their picks. Automatic marks are labelled as such in the table.
• Manual genotyping ▸ Show marked standard wells… — lists the wells that carry a mark, i.e. what the plate will be fitted to.
• Manual genotyping ▸ Undo last pick / measurement (Ctrl+Z) and Manual genotyping ▸ Clear picks / measurements in all wells… (it asks first; the picking bar's Clear shown wells clears only the wells on screen). To remove one particular peak: right-click it ▸ Remove the pick here, or hold R and click it (if it was a standard band it is dropped from the standard too).
• Manual genotyping ▸ Tag duplex species for MF (hand picks)… (at the bottom of the menu; the CTCE review does this for a whole plate) — tags the last-picked position's peaks HOM1/HOM2/HET1/HET2 so the MF column can be filled in (below).
• Manual genotyping ▸ Save peaks table… — CSV (Excel-ready), .xlsx or JSON; rows grouped by sample and ordered by scan, each with the call the picks add up to (call, confidence, minor fraction — the same rules as scorer.py peaks). Choose HTML report for one genotype per well. The pick table shows the call live in its last column.
• Paging (View ▸ Page forward / Page backward, ↓ / ↑, PgDn / PgUp) works while picking; the table keeps every well you visited, so a whole run is saved in one go.
• Ladder bands for fragment sizing are marked from Fragment analysis ▸ Mark picked peaks as ladder bands… (pick them in this mode first).
• Manual genotyping ▸ Picking options… ▸ Add +A (A-addition) peak (off by default) tags the Taq A-addition trailing a main peak; leave it off when two alleles sit close together. Manual genotyping ▸ Picking options… ▸ Mark start/end from the 2nd derivative (off by default) marks where each peak lifts off and returns. Manual genotyping ▸ Picking options… ▸ Pick on any channel (auto), or Lock picks to Ch1–Ch4 to pick only on one channel.

The internal standard
The four standard peaks are ONE fragment (one length in bp). CTCE separates them by sequence: two homoduplexes (peaks 1–2, differing by the SNP base) and two heteroduplexes (peaks 3–4, a mismatched Watson/Crick pair). Allele fractions come from the relative areas of these duplex peaks — no size ladder is involved.

Areas and fractions
• A picked peak's area runs between its own two valleys (at most 0.95 × the run's peak spacing), so two close alleles do not share area.
• Two main peaks within max(8 scans, 1.6 × peak spacing) count as a heterozygote pair; the fraction is small / (small + large).
• MF (mass-action fraction) for a tagged position:
```
  MF = (A_MUT + ½·A_HET) / (A_WT + A_MUT + A_HET)
  ai = A_HOMO1 / (A_HOMO1 + A_HOMO2)
```
  A_WT and A_MUT are the homoduplex areas, A_HET both heteroduplexes together. A clean heterozygote reads MF 0.5; below about 5 % the mutant appears only in A_HET. Peak count decides the split: 4 = 2 homo + 2 hetero, 3 = 1 + 2, 2 = 2 + 0."""),

    ("Auto genotyping menu", """\
• Auto genotyping ▸ Semi-automatic standard… — learns this plate's internal standard from your marked wells (at least 2; 3–5 spread across the columns is better) and places it in the others. Each placement is reported with how it was found, so position-only finds can be checked.
• Auto genotyping ▸ Use a saved standard… — gives this plate a standard learned on an earlier plate of the same assay, so it needs no marks of its own. A plate that has marks still fits those first.
• Auto genotyping ▸ Forget learned standard… — asks, then drops the learned or borrowed standard.
• Auto genotyping ▸ Genotype plate (SNP engine)… (Ctrl+G) — genotypes whole runs with the SNP engine: the standard found by the plate's own agreement (“plate vote”) or placed from a template (REV3L_668, REV3L_672…), which also names alleles past 2 (“2/4”). The results fill the same table, plate map, overlay and Save. Running it again keeps your corrections. The plate note gives the standard's spacing; if it is unlike a CTCE standard (bands normally at about 0 / 0.27 / 0.82 / 1 of the span from Homo1 to the last heteroduplex), the note says so: check the standard, the vote may have taken a primer front or a satellite.
• Auto genotyping ▸ Auto-genotype sample window… — calls every well in the list (only your selection, if you made one). The table under the graphs shows well, call, fraction, the four duplex areas and their significance, flags and, for a no-call, the reason. Double-click a call, genotype or its IS peaks to correct them. Type any genotype (2/4, 4, 1/2…) or pick a call, with an optional note. Corrections are saved, shown in yellow, keep what the engine said, and are listed with their time in the edit window; Revert to engine undoes one. Running the engine again keeps your corrections.
• Auto genotyping ▸ Review queue… (Ctrl+R) — a strip above the genotyping table that walks through the wells of the open runs one at a time. Each well comes to the top of the graphs, zoomed on its standard, with its table row marked and the reason it is in the queue (no-call, its flags, a new allele). The list on the left chooses which wells: To check (no-call, flagged or new allele, not yet answered; the default), No-call, Flagged, New allele, Not reviewed, Edited, All. Keys: J / K next / previous well; 1 hom 1, 2 hom 2, H het 1/2, N no-call; E or F2 the full editor (for 2/4 and a note); Enter accepts the call as it is; U undoes the last answer, back through the session; Esc closes the strip. Setting a call goes on to the next well. An answer is a correction like a double-click (yellow, kept with what the engine said, in the history); an accept is noted in the history as "accepted" and saved as reviewed in the library, so the well leaves To check, also after a restart and after genotyping again as long as the engine's answer is the same. The counter says how many of the list are done.
• Auto genotyping ▸ Channel roles (standard / sample)… — which channel holds the standard and which the sample. A wrong pair does not fail loudly — it scores the sample as the standard — so both on one channel is refused.
• Auto genotyping ▸ Minimum minor allele for a het… — the smallest minor-allele fraction counted as a heterozygote (0 = the engine's own rule). A smaller second band is reported but not called het. Remembered with the plate.
• Auto genotyping ▸ Save genotyping table… (Ctrl+S) — everything the table shows, as CSV / .xlsx / JSON, with the genotype, the engine's answer for corrected wells and the edit history.
• Auto genotyping ▸ Library contents… — which runs in the library/ folder have standard marks and calls.
• Auto genotyping ▸ Export library for ML… — every stored call and correction as training rows (see MARK_LIBRARY.md).
• Auto genotyping ▸ CTCE analysis… — cycling temperature capillary electrophoresis (see the section CTCE analysis).
• Auto genotyping ▸ CTCE review (mutation engine)… — the trained mutation engine scores whole runs, and you confirm or correct it well by well (see the section CTCE review).
• Auto genotyping ▸ Open MeltScope (melting profiles)… — starts MeltScope, the melting-profile program for fragment design and melting maps, in its own window (what it is: the section MeltScope). Limoncello looks for it in ~/MeltScope-MAMA (with its own .venv); if it is elsewhere you are asked for its folder once, and it is remembered. In the CTCE review, Melting… opens the run's fragment in MeltScope: its project is kept as library/melt/<fragment>.varmelt.json (save it there from MeltScope the first time). If MeltScope stops at once, its message is shown (from library/melt/meltscope.log).
• Auto genotyping ▸ Assay alleles (bases of Homo1 / Homo2)… — which base each homoduplex band is, for the assay of the runs open (the rs number in the run name, e.g. OY_rs1695_… → rs1695, or any name you give). Type the two bases, or fill in the rs number and the two primers (the forward primer on the clamp side, without the clamp) and press Predict: MeltScope works out which homoduplex is more stable and so elutes first (Homo1), and the order of the two heteroduplexes (it needs network access for the sequence). The prediction is of the order only, from melting calculations (in Per's papers the order was right for 27 of 27 fragments); check it against a well of known genotype before relying on it. After Save, the genotyping table's bases column shows each genotype in bases (1/2 → G/A, 2 → A/A), and Save genotyping table writes it too. Kept in library/assays.json with where the bases came from.
Marks, calls and learned standards are kept in the library/ folder beside the program, so a restart does not lose a marked plate."""),

    ("CTCE analysis", """\
Cycling temperature capillary electrophoresis (CTCE) separates the duplexes of a fragment by how they melt (Ekstrøm, Bjørheim & Thilly 2007). Raising the temperature moves the partly melted duplex peaks later, while ssDNA, primers and the labelled oligo keep their relative position. Too cold: all duplexes still run as one peak; in the window: they resolve (four peaks for two variants — two homoduplexes, two heteroduplexes — up to n² for n variants); too hot: they stop moving apart and merge again.

Auto genotyping ▸ CTCE analysis… finds the peaks of interest of a plate and measures them:
• **Plate** — the runs of one plate (folders that differ only by RunNN). Each run's temperature is read from its .rsd, and the runs are ordered by it, so a hotter run done first still shifts the right way.
• **Sample channel** — the analysis uses ONE channel, the strongest by default. **Internal standard** — choose its channel when the plate carries one, or **Auto (clearest)**: no dye-overlap matrix is applied, so the standard also shows in the neighbouring channels; Auto searches every channel except the sample's and takes the clearest unclipped copy. Its bands then line the runs up (offset and stretch). Without it the runs are lined up on the early primer peak.
• How the peaks of interest are found:
```
  two or more temperatures   peaks that move LATER as it warms, each by its
                             own amount, are the melting duplexes; peaks that
                             hold still (ssDNA drifts slightly earlier) are
                             static
  one temperature            by shape: a duplex has a sharp front and a tail,
  (optimal run, or reruns)   ssDNA is symmetric; reruns count as replicates
                             and the fractions get a ± SD
  your picked peaks          tick "Use my picked peaks as template": click the
                             peaks of interest in one or a few wells with
                             Manual genotyping ▸ Manual peak picking…, and the
                             same pattern is found in every well (it may sit
                             a little earlier or later in each well)
```
• **Measure Homo1 / Homo2 / heteroduplex blocks** (on by default) — the quantification step for the whole plate:
```
  a species       = its main peak + shoulder + Taq stutter (~15 scans
                    later), measured together as one block: 10 scans
                    before the main peak to 30 after, on a near-flat
                    baseline; touching blocks share the valley after
                    the first one's stutter
  merging hets    = Hetero1 and Hetero2 whose valley stays above 20 % of
                    the smaller one are measured as one area under one
                    line (split at the valley only to show each): each
                    counts half towards the homoduplexes, so the split
                    does not matter
  the pattern     = learnt by the plate itself, as migration-time ratios
                    (stable from capillary to capillary): Homo1 the largest
                    species, Homo2 beyond Homo1's cluster at the ratio the
                    strong wells share, then up to two heteroduplexes
  never a species = peaks seen not to move between temperatures, and
                    peaks at the same ratio to the early peak in most
                    wells without a stutter (ssDNA) -- except a peak far
                    taller than anything else there: that is Homo1 sitting
                    where the other run had a peak
  temperature     = the one where most wells resolve all four species
                    (ties: the warmer); reruns there are replicates
```
  The minor-variant fraction is p = (A_Homo2 + ½ A_het) / A_total. Checked against hand-integrated areas of 96 wells (#19_20, 55 °C): Homo1 and Homo2 within 1–3 %, minor fraction within 0.03 in 85 % of wells. On another fragment (#8) the agreement is weaker (within 0.05 in about 70 %): check a new fragment against wells you have integrated yourself. Picked peaks (template) take precedence over the pattern.
• **Out-of-scale peaks** — when the sample channel clips (flat top at the 16-bit limit), the clipped stretch is rebuilt from the strongest other channel that carries the same dye's crosstalk, scaled by the gain fitted on the unclipped part of the same well. The well is flagged "clipped peak measured in channel …".
• **Peaks moving over one another** — as the temperature changes the species move and other peaks do not, so a peak resolved at one temperature can hide under a species block at another and inflate it; a big one changes the minor fraction. Every well is therefore also measured at the plate's other temperatures (where they resolve the same species), each compared with its plate's median there, and a well whose fraction moves differently from the plate is flagged "temperatures disagree …", naming the species whose share moved most — look there, at both temperatures.
• **Add stutter to its parent peak** — (without the block measurement) a smaller peak a few scans behind a duplex peak (Taq stutter / +A) is reported and, ticked, counted with its parent. Peaks you picked are never merged.
• The table: per well the temperatures, method, peaks of interest per run, the run measured, the species (Homo1/Homo2/Hetero1/Hetero2), the fractions (± SD over replicates), the minor-variant fraction and flags (one temperature, merged again at the top temperature, clipped peak, species not found, temperatures disagree, below detection, no product). **Save table…** writes it as CSV.
• **Double-click a well** (or Show well): its runs are overlaid, lined up as the analysis did, with the peaks marked — red ▼ species / peaks of interest (Homo1 … or P1, P2 … when picked), orange ▽ the rest of the block (stutter), grey ○ static.
"""),

    ("CTCE review (mutation engine)", """\
Auto genotyping ▸ CTCE review (mutation engine)… opens the selected runs in a review window: one screen, one well. The mutation engine (trained on the 96-tumour and SIDS plates) finds the main wild-type peak in the sample channel and calls each well **mutant**, **uncertain**, **wild type** or **no product**, with a probability and the peaks it saw named as duplexes (wild type, mutant homoduplex, heteroduplexes) with their areas. A well is **no product** when its main peak is under 300 counts, or under 10 % of the run's median main peak (the median of the wells above 300 counts, so a plate that is mostly empty or failed still shows its empty wells as no product). A well whose main peak is under 5,000 counts is **low product**: never called mutant, since poor PCR gives artefacts that look like duplexes (on the Lavage plates 55 false mutants against 3 real ones below that height) -- the old scoring's cut-off. Judge it yourself if it matters. A **mutant** call needs a heteroduplex pair: a mutant always forms heteroduplexes with the wild type, so a well with only a second peak (common with weak PCR) is called wild type, with a warning giving the model's probability.
• **Two engines.** The Engine box at the top chooses: **auto** (the default) uses gen-2 when the run's optics card shows an internal standard on the green laser, otherwise gen-1; **gen-2** or **gen-1** forces one. The info panel says which engine scored the run, and why gen-2 was not used when auto fell back to gen-1.
• **Gen-2: the internal standard as a ruler.** Each well's standard (Ch3+Ch4) is matched band by band to the plate's template, so differences in capillary speed and temperature drop out. The sample's peaks, pooled over the plate in standard coordinates, become the plate's species: one that co-elutes with a standard band is named after it (S1, S2, …); any other is a **novel** peak, named by where it sits between the flanking bands (novel S2+0.39 = 39 % of the way from S2 to S3), the measure the KRAS classification tree uses. The plate decides the roles itself: a species that holds a well's whole product in some wells is a homoduplex, the homoduplex that dominates most wells is the wild type, and the rest are heteroduplexes. The tallest peak of a well is never assumed to be the wild type. Calls: **wild type**, **mutant** (with the mutant fraction = (mutant homoduplexes + half the heteroduplexes) / total area), **homozygous mutant** (fraction ≥ 90 %), **novel variant** (a species the standard lacks), **uncertain** (a broad lump where a duplex should be), **no product**, and **no call** (no standard found in the well).
• Gen-2 view: dashed orange lines with S1, S2, … at the bottom mark where each standard band puts the sample's peak in this well (purple: a novel species); the upper panel also shows the standard's own trace, moved onto the FAM trace. The grey band is the other wells, each mapped onto this well's ruler.
• **Gen-2 pattern mode: a standard made from a mutant sample.** On plates where the standard is the PCR product of one sample with a variant (the mtDNA LCM plates: a hit from a microtome cut made into the standard, ATTO532 in Ch4, injected before the sample), the sample's duplexes co-elute exactly with the standard's, and the gaps between bands change from capillary to capillary more than one ruler can follow. Gen-2 sees this (the sample runs on top of its standard) and switches to pattern mode by itself; the info panel says "pattern mode". In each well it finds the standard's four product bands — S1 and S2, the homoduplexes, then S3 and S4, the heteroduplexes — by their gap pattern, the standard's own band heights, co-elution with the sample and mass action (het × het ≈ homo × homo), and reads the sample's **heights** on them, as the hand-scored 3D keys were made. The mutant fraction = (mutant homoduplex + half the heteroduplexes) / the four, from wild type dominant to mutant dominant.
• **Wild type in pattern mode, on a four-band standard,** is S1, the first homoduplex: so it was on every hand-scored plate (cases 170 and 231, Liver13). If a plate's variant runs the other way, press **Swap wild type** (top of the window): S2 becomes the wild type, every fraction becomes 1 − its value, and the choice is kept for the run (library/ctce_plates.json). The info panel warns when S1 is missing from many wells that have S2.
• **A standard of more than two alleles** (made from a tumour with several variants: MIT149 P1F14's has three homoduplexes and four heteroduplexes). Pick all its peaks in a well (up to nine) and Mark peaks as standard: type the role of each in scan order, H for a homoduplex and X for a heteroduplex (H H H X X X X; three homoduplexes and one heteroduplex on four peaks is H H H X), and they are named HOM1…, HET1…. Do it in a row of wells. The review then reads the plate in pattern mode as you marked it: the standard's four tallest bands are fitted in each well as usual, the weaker ones put where your marks place them against those four; which pair of alleles each heteroduplex belongs to is worked out by mass action over the plate (the info panel lists it); each allele's fraction is its homoduplex plus half of its heteroduplexes (the notes list every allele); an allele counts towards the call when both bands of a heteroduplex pair of its own stand above their detection floor, paired with the reference or with an allele already counted; or when its homoduplex is at least a quarter of the well. At mutant fraction p the heteroduplex bands are p·(1−p) each and the homoduplex p²: the heteroduplexes show from a few per cent to about 97 %, and near homoplasmy, where they vanish (99 % mutant: 1 % each), the homoduplex alone (p² ≥ 25 %, p ≥ 50 %) counts — every fraction from the floor to 100 % is covered. The detection floor is measured on each plate: for each band, the quietest half of the wells give its background (stutter, shoulders and junk come back on the same band in every well), and the floor is that background plus four spreads, never under 0.5 % (the info panel lists them). So a small variant beside a large one is seen — mtDNA spots can carry several variants: 5 % beside 40 % gives heteroduplexes with the reference of 0.05 × 0.55 = 2.75 % each — while background on one band alone is not a variant. A confirmed variant is called mutant even under 3 %. The reference is one per plate, never a well's own biggest peak: each spot's fraction runs from 0 % (homoplasmic reference) through heteroplasmy to 100 % (homoplasmic mutant). No wild type is assumed: the bands are named by elution (HOM1, HOM2, … HET1, …), and after the whole plate is read the homoduplex that is the biggest in most wells is the plate's reference (most common); the mutant fraction is everything but it, so an LCM spot whose biggest peak is another homoduplex scores high. The info panel says how many wells each homoduplex led; Swap wild type moves the reference to the next homoduplex. Peaks the standard lacks (F10's two extra heteroduplexes, B06's fourth variant) are listed as novel, as before.
• **One well with roles is enough.** The other wells are fitted from it; wells marked earlier as an ordinary four-band standard (HOM1 HOM2 HET1 HET2) give the larger standard's four tallest bands. Once a run has a well marked with roles, the dialog for more wells with the same number of peaks comes filled in with them: press Enter.
• **The variant list of a fragment.** Every variant seen in a fragment gets a number and keeps it on every plate of that fragment (the fragment is the P#F# in the run name, MIT149_P1F14 → P1F14; for run names without one, press Fragment… in the CTCE review and give any name, e.g. BRCA1-ex11, for this run and, if you like, the other runs open). The standard's alleles are 1…n; others are 4, 5, … In the CTCE review, right-click a peak ▸ new variant V4: homoduplex, or V4: homoduplex / heteroduplex to add its other peaks. The engine also proposes variants it finds recurring on a plate (peaks clear of the standard's bands that rise and fall together and fit mass action); the info panel lists them as V5? and right-click ▸ keep the variants found on this plate puts them on the list. Proposals change no call. A listed variant is measured in every well at its place on the standard's ruler, its fraction is shown (Variants: V4 37.6 %), and it counts towards the call, like the standard's alleles, only with its heteroduplexes present or its homoduplex at a quarter of the well. Its peaks count as product, so a spot dominated by it is no longer "no product". The list is kept in the library folder (ctce_variants.json), per fragment and per standard.
• **Your marked standard bands lead the gen-2 ruler too.** Mark the standard's bands in a few wells (any names but lengths: HOM1–HET2, S1…, or none) and the ruler is laid where you marked it, with as many bands as you marked, so a tall primer or ssDNA cluster ahead of the standard is not taken for it; marked wells map on your marks exactly, and the info panel says "ruler from your standard marks". Whether a plate is read with the ruler or in pattern mode is decided as before, without the marks: on a standard made from a mutant sample the ruler's single dye offset misreads the compressed edge capillaries (MIT149 P1F14, columns 11–12), where pattern mode, which measures the offset in each well, is right. Gen-1 uses no internal standard, so marks do not change it.
• **Your marked standard bands** lead pattern mode: mark the four bands (**HOM1, HOM2, HET1, HET2**) in the standard trace of a few wells with the manual marking, then open the run again in the review. The marked wells keep your bands, their gaps set the plate's pattern and how much each gap may vary, and the sample's offset to the standard is read from them (a sample that runs ahead of its standard, as on MIT149 P1F14 at −15 scans, is otherwise mistaken for the sample's own bleed into the standard channel). A plate you have marked is not refused for low co-elution. The info panel lists the marked wells.
• **Other variants** in pattern mode: sample peaks off the four bands are listed under "Other peaks", placed on the well's own S1 → S4 ruler (0 = S1, 1 = S4, free of capillary speed); peaks at the same place in several wells are pooled into a named species. "other @1.40" has a standard band under it (a variant also in the standard's sample); "novel @0.75" has none — a variant the standard does not carry. The well's call stays the main variant's; a purple dot on the plate map marks wells with a novel peak.
• **Preamp checks** (runs named NP1, NP16, NewPreamp6, …: CE at 27 °C to see whether a new preamplification holds template) are not CTCE runs; the review says so and does not score them.
• Correcting with gen-2: each click is named by the nearest band or species (S3 het, S2 wild type, …), or as a novel peak by its position between bands, never by its height. Right-click a clicked peak to choose its name yourself from the plate's species, or "novel". Drag across a peak to mark the top of that span (for a peak a click snaps away from). Peaks of a variant the standard lacks count in "Mutant fraction from your peaks": as that variant's homoduplex or as a heteroduplex (half), by mass action; the line below says how each was counted, and right-click ▸ other variant: homoduplex / heteroduplex changes it. A second line gives the fraction by mass action from the reference homoduplex and the heteroduplexes only (hets ≈ 2·p_mut·p_ref, reference ≈ p_ref²), for a variant whose own homoduplex is too small to find: MIT149 B06 gives 85 % (all peaks 75 %). Which of another variant's peaks is its homoduplex is decided by mass action ((heteroduplexes)² ≈ 4 × reference homoduplex × variant homoduplex), not by position: a new variant's homoduplex may run behind the standard's (MIT149 B06: the dominant peak behind HOM3 is a new HOM4); right-click to say otherwise. A marked well whose spacing is far off the other marked wells' is left out, with a note (a peak named wrongly). Gen-2 reviews are not used to retrain gen-1.
• **The sample is always physical Ch2 (FAM).** Channels are shown as physical channels with their dye and filter (e.g. "Ch2 FAM 520DF20"), never as base letters: which base a channel stands for depends on the chemistry (ET terminators, ET primers, genotyping dye sets).
• The window: the plate map (fill = engine call, green ring = reviewed), the well's call, optics and peaks on the left; the trace on the right — upper panel the whole region, lower panel magnified in height.
```
  Enter       Correct     the engine's peaks and call are right
  W           Wrong       the engine's peaks are cleared: click the right
                          peaks (each click snaps to the top of the nearest
                          peak, so a small one beside a tall one can be
                          picked), then Enter;
                          Backspace removes the last click, right-click the
                          nearest one, Esc cancels
  A           Add / edit  the well's peaks stay in, named as they
                          are: add missing ones, right-click to rename or
                          remove, then Enter
  R           Remove      the well's peaks stay in; each click takes out
                          the nearest one (⌫ puts it back), then Enter.
                          In correction mode A and R switch between adding
                          and removing
  B           No product / bad PCR
  U           Can't tell
  ← →         previous / next well
```
• **Add / edit peaks (A) and Remove peaks (R).** Add / edit: instead of Wrong, which starts from no peaks, start from the well's peaks as they stand — the engine's, or yours if you corrected the well before — with their names kept. Click (or drag) to add a missing peak, right-click a peak to rename or remove it, Enter saves the well as corrected. Remove peaks (R) starts the same way, but each click takes out the nearest peak — for a well where only one or a few peaks are wrong; Backspace puts the last one back, and A / R switch between adding and removing.
• **Naming clicked peaks.** The tallest is the wild type; the others are named by the explanation that fits mass action best (one or two mutants, up to nine peaks), with one rule from where duplexes run: when the peaks fall in a group close to the wild type and a group clearly further away, the close ones are homoduplexes and the far ones heteroduplexes. So a mutant homoduplex beside the wild type is not taken for a second mutant's merged heteroduplex pair, however weak the heteroduplexes are. Right-click a peak to give it a role yourself; that always wins.
• Every verdict is saved at once in the library/ folder with the engine's answer beside it, so the engine can be retrained on what you confirmed and on how it erred. A note can be added to each well.
• **Zoom.** Mouse wheel: zoom in time around the cursor. Shift+wheel (or Ctrl+wheel, or the + / − keys): the lower panel's height, from 0.5 to 120 % of the main peak (its y-axis says which). 0 or **Reset view**: back to the default. The buttons Height + / Height − / Narrower / Wider do the same, and the toolbar under the graphs gives box zoom, pan and back/forward. The view is kept from well to well, so a plate can be stepped through at the same magnification.
• **Peaks that are not sample** are marked × with their kind and left out of the call. Each peak's colour over the four channels is compared with the run's own FAM signature (measured on the run itself):
```
  ladder    a Ch2 peak under an ET-ROX ladder peak (Ch1 far taller than
            FAM's own bleed into Ch1); the ladder's FAM donor puts 20-35 %
            of each ladder peak into Ch2
  spike     at most 3 scans wide and the wrong colour (dust, bubbles,
            current spikes)
  dye ChK   another dye's measured leak into Ch2 explains the whole peak
            (e.g. a strong internal standard); a sample peak merely sitting
            on the standard is kept
```
  A peak you click that looks like one of these is labelled with a question mark and a warning; your click still counts.
• A clipped main peak is rebuilt from the channel FAM bleeds into most, never lower than its clipped height; the info panel says so.
• **Bad current.** A capillary the optics card flags for bad current (dead, dropping or spiking) has a dark bar under its well on the map, a warning in the info panel, and bad_current = yes in the saved table. Its peaks may sit off the other capillaries', so judge it with care.
• **Optics card…** (button) shows what the instrument's optics were for the run (see Comments ▸ Optics card…), and warnings such as a green laser that was off.
• **Scorer's calls…** shows a scorer's calls (an answer key CSV: well and code, with the run's name or its fragment and plate, such as the Lavage key) beside the engine's. The info panel gives the scorer's call, whether the engine agrees, and the sample's duplicate (7A / 7B) with both calls; a black corner on the map marks a well where they differ, and D jumps to the next one. The line under the legend counts agree / differ / engine uncertain. The key is remembered for the next session, and the saved table gets scorer_code, scorer_sample and scorer_agrees. Agreement is by class: wild type, mutant (any fraction) or no product; an engine "uncertain" or "low product" is counted apart.
• **Save table…** writes the calls and verdicts of the run as CSV.
• **Melting…** opens the run's fragment (the name from Fragment…) in MeltScope, to see where its duplexes melt (see the section MeltScope).
• Retraining: the program ctce_retrain.py (run it from a terminal: python3 ctce_retrain.py; it needs scikit-learn: pip install scikit-learn) turns your verdicts Correct and Wrong into training examples, refits the engine with them, compares old and new on each reviewed run left out in turn, and writes models/ctce_reviewed.npz. The engine keeps using models/ctce_gen1.npz until you copy the new model over it. Reviews from several runs make the comparison meaningful."""),

    ("CTCE pool review (two temperatures)", """\
Auto genotyping ▸ CTCE pool review (two temperatures)… is for pool studies with no engine call, such as the Rev3L 2011 pools: two primer sets per plate (rows A–D and E–H), one pool of individuals per well, a wild-type internal standard, and each plate run twice at different temperatures (run folders p<n>_<date>_run1 and _run2). Choose the folder that holds the runs.
• **Plate, Run 1, Run 2** choose what is shown. When one temperature was run more than once, the run with the most wells is taken; the Run boxes pick another.
• **The traces.** Run 1 above, run 2 below, on one x axis: the well (blue), its neighbouring wells (thin grey), the median trace of its half of the plate (thick grey) and the internal standard (orange). Heights are relative to the well's own wild-type peak.
• **Two halves.** Rows A–D and rows E–H hold different primer sets, so each half is treated as its own plate: neighbours do not cross the line on the map between rows D and E, and the median and the sample's offset from the standard are taken per half.
• **Guide it with your marks.** The standard is found as the tallest peak in the standard channel; a dye front or primer peak taller than it would be taken instead. Mark the standard in a few wells of each run (Manual genotyping ▸ Mark peaks as standard…, named WT or STD, or as the well's only mark) and open the plate again: marked wells keep your band, the standard channel is the one your marks sit on, the other wells look for their standard only near your marks, and each half's offset is read from its marked wells first. The info panel says "standard as you marked it" or "found near your marks".
• **x axis.** "from wild type" (scans from the sample's wild-type peak) is the default: it lets the two runs be compared even when they ran with different programs (voltage, run time) -- the info panel warns when they did. "standard scale" divides by the standard's scan; "raw scans" is as recorded.
• **What a variant looks like.** Heteroduplexes of the fragment show in this well and not in its neighbours, and move with the temperature as the wild type does; peaks that stay put while the wild type moves are not duplexes of the fragment.
• **Bad current.** A dark bar under a well (left half run 1, right half run 2) and a warning: that capillary's current died, dropped or spiked.
• **Verdicts.** V variant, C candidate, N not a variant, U can't tell, Delete clears; ← → move, ↑ ↓ jump a row. Each is saved at once in the mark library of both runs (key pool_review), with the note. Save table… writes every marked well of the folder to a CSV.
"""),
    ("MeltScope (melting profiles)", """\
MeltScope is a separate program, the companion to Limoncello for designing and understanding CTCE fragments. Limoncello reads the peaks a CTCE run produced; MeltScope works out, from the DNA sequence alone, how a fragment and its variants melt, and so where their duplexes should run. It is Per's re-implementation of the Variant Melting Profile tool (Ekstrøm, Nakken, Johansen & Hovig, BMC Res. Notes 2015), source code on GitHub as Melt-with-MAMA (the Python package varmelt, with a Qt desktop window).

What it does
• **Melting maps.** For a fragment (with its 42-nt GC clamp) it computes the melting temperature of every base, for the reference allele and for the variant, and draws the two profiles on top of each other. Where they differ, CTCE can tell the alleles apart.
• **Heteroduplexes.** With Heteroduplexes ticked it also computes the two mismatched duplexes (e.g. G·T and A·C for an A>G SNP), so the four CTCE bands — Homo1, Homo2, Hetero1, Hetero2 — can be predicted in order.
• **Simulated CE.** For a wt/mut pair, Simulated CE… (Ctrl+E) draws the CTCE electropherogram to expect before primers are ordered. It is an approximation, not a measurement (the window and the chart say so): the times come from a simple two-state run model (Ekstrøm, Warren & Thilly, Electrophoresis 2012;33:1162) fitted on BRAF exon 15 (Hinselwood, Abrahamsen & Ekstrøm, Electrophoresis 2005;26:2553), BRCA1 rs799923 (Ekstrøm, Bjørheim & Thilly, BMC Genet 2007;8:54) and rs1695 on OY plate T9. It shows the four peaks in order, their sizes from the mutant fraction (a slider; mass action, so a rare allele shows mostly as heteroduplexes), times from that run model (the nine BRAF and T9 peak times within 0.16 min, shown in the minutes of the chosen run), and the peak shape with its Taq stutter / +A satellites as measured on T9. For other fragments read the pattern, not the exact minutes. It simulates the pair drawn (ticked) in MeltScope's chart. 3 alleles… does the same for a sample with two variants of one fragment (nine peaks, a slider per variant). Injection (normal or double) and a labelled-primer peak can be shown; the detection limit starts at the paper's 0.3 %. The run model is fitted on three published CTCE fragments (including one run at 17 temperatures), and a Cycling ± control shows narrow versus wide temperature cycling. A Heteroduplex gap × control spreads the two heteroduplexes apart (the computed gap is often only 0.4–0.5 °C, measured gaps were 0.8–2 times larger); the BRCA1 run starts at ×2.4, so the least stable heteroduplex leaves the main peak first, then the other, then the mutant homoduplex.
• **Primer design.** From an rs number (dbSNP) or coordinates it fetches the sequence around the variant and designs PCR primer pairs with Primer3, with the GC clamp on the side that gives a clean melting slope; an in-silico PCR checks that the pair makes one product. It also designs MAMA allele-specific primers and tiles long templates (e.g. the whole mtDNA) into overlapping CTCE fragments.

What Limoncello uses it for
• **Naming the bands in bases.** Auto genotyping ▸ Assay alleles (bases of Homo1 / Homo2)… → Predict runs MeltScope in the background on the assay's rs number and primers: the more stable homoduplex elutes first and is Homo1, so the allele numbers 1 and 2 of the genotyping table become bases (rs1695 with Per's 2006 primers: Homo1 G/G, Homo2 A/A, Hetero1 G·T, Hetero2 A·C).
• **Looking at a fragment.** Auto genotyping ▸ Open MeltScope (melting profiles)… opens it; in the CTCE review, Melting… opens the run's fragment.
• Nothing in Limoncello's calls depends on MeltScope: it is optional, and the genotypes are the same without it.

What to trust
• Melting calculations predict the ORDER of the four peaks well (right for 27 of 27 fragments in the 2007 study and 12 of 12 KRAS mutants), but not how far apart they run: use the usual layout (0 / 0.27 / 0.82 / 1 of the span) for spacing, never the predicted distance.
• An A↔T change (e.g. BRAF V600E: A·A and T·T heteroduplexes) cannot be put in order from melting alone; check such an assay against a well of known genotype.

Installing and finding it
• MeltScope has its own Python environment and is started as its own program, never inside Limoncello. Limoncello looks for it in this order: the folder you chose before (remembered in library/prefs.json), a meltscope command, then ~/MeltScope-MAMA with a .venv inside. If it is not found you are asked for its folder once.
• To install: git clone the Melt-with-MAMA repository into ~/MeltScope-MAMA, then python3 -m venv .venv and .venv/bin/pip install primer3-py PySide6. Predicting from an rs number needs network access (NCBI and UCSC).
• A fragment's melting work is kept as library/melt/<fragment>.varmelt.json; save it there from MeltScope and Melting… opens it next time. If MeltScope stops at once, its message (library/melt/meltscope.log) is shown."""),

    ("Fragment-length sizing", """\
Fragment analysis ▸ Size selected wells… sizes the sample's peaks in bp against a ladder run in its own channel, as Genetic Profiler does. It is a different analysis from peak picking and CTCE genotyping.
• Dye overlap: every dye also shows up in its neighbours' channels (on MegaBACE plates HEX reads at 56–109 % in the NED channel), which leaves pull-up copies of strong peaks. Sizing removes it first with a spectral overlap matrix — the run's own Genetic Profiler calibration (xtm/xtalk.tdb) or one measured from the plate's single-dye matrix-standard wells, found automatically. Choose with Fragment analysis ▸ Dye-overlap correction (Automatic (run calibration, else single-dye wells), the default; The run's Genetic Profiler calibration; Measured from the plate's single-dye wells; or None (raw channels)); Fragment analysis ▸ Dye-overlap matrix of this run… shows the matrix, where it came from, the dye on each channel, and how well it works: the crosstalk left on the run's clean single-dye peaks with and without it.
• Every channel is baseline-corrected before peaks are found; a peak must stand 50 units above the baseline. Peaks below half the smallest ladder band (the primer/dye blob) are left out.
• Each sized peak gets a quality score 0–100 from the ladder fit, signal/noise, peak shape, dye pull-up, position inside the ladder and clipping; the flags column says which lowered it.
• Fragment analysis ▸ Show fragment sizes on traces labels each ladder band with its length in bp (bold, under a ▼: dark red = on the curve, orange = more than 1.5 bp off the curve through the other bands, grey = left out of the curve), so you can read the ladder straight off the trace, and the sized peaks (green: quality ≥ 80, orange: lower); Fragment analysis ▸ Label peaks with quality ≥ sets the cut-off and Fragment analysis ▸ Dye-corrected traces shows the channels with the overlap removed.
• Ladder: picked from the ladder library — bundled commercial standards (MegaBACE ET400-R/ET550-R/ET900-R, GeneScan 120/350/400HD/500/600/1200, Promega ILS 600 and WEN/CC5 ILS 500, Beckman CEQ 400/600, MapMarker 400/500/1000/1500 (Eurogentec/BioVentures), Geneflo 1000) and your own.
• Fragment analysis ▸ Size-standard ladders… manages the library (Fragment analysis ▸ Import ladder… and Fragment analysis ▸ New custom ladder… go straight there): New, Import (a ladder JSON, a list/CSV of lengths, or a Genetic Profiler .tdb), Edit, Duplicate, Delete, Export. Bundled ladders are read-only; duplicate one to change it. Your ladders are kept in library/ladders/.
• A ladder can list bands to exclude from the fit (the vendor's “do not use for sizing” bands are already excluded), a display colour, and its usual channel.
• Channels are physical (1–4, or 5 on a LIZ instrument). On a MegaBACE genotyping plate the ET-ROX ladder is usually Ch1 (Run info shows the dye per channel).
• The fit is reported as leave-one-out error (rms / max, in bp) — an honest number, since a fitted curve always passes its own points.
• Automatic ladder: every kit is tried in every channel of wells spread over the run, the selected wells first; the kit and channel clean in the most wells win. The run's note says what was found (“found”, “kit uncertain — X fits nearly as well, name the kit if you know it”, or “no size standard recognised”).
• Test plates with the ladder in a few wells only (e.g. a polymer test with ET900-R in H01 and H12): one well is enough when its fit is very strong (30+ bands, tight, little left unexplained). Otherwise the whole plate is searched, which takes a few minutes for 96 wells — or name the kit.
• A primer/dye front far taller than the ladder (tens of thousands against bands of a few hundred) no longer hides the ladder: the ladder's peak thresholds ignore a few towering peaks, and a peak many times taller than the bands is never taken as a band. Bands buried in the front (often 60–125 bp) are simply left out, and long ladders (ET900-R, 60–900 bp) are fitted with a curve that follows their bend.
• No ladder found, or only one fragment matched: you get a warning and NO lengths. Treat that as “not measured”.
• **Never size CTCE runs this way.** Their internal standard is a few same-length conformers, not a ladder, and it can line up with a GeneScan table convincingly enough to give believable but meaningless numbers. Use peak picking and MF instead.
• Results: Fragment analysis ▸ Sized peaks table… lists every sized peak (sortable; the ladder bands on request; low-quality peaks in red) with each well's warnings; double-click a row to show the well. When sizing ends it offers to save a CSV/JSON table or an HTML report; Fragment analysis ▸ Save the last sizing table… saves it again.
• Checked against Genetic Profiler 2.2 on its own demo plates: the same ladder bands in 99.4 % of cases, sizes within 0.1 bp for 95 % of peaks, no dye-specific offset."""),

    ("Comments and run info", """\
• Comments ▸ Dye order of this run… — fix the dye order for the run of the selected well (Automatic = what its files declare, else the general setting). Its traces are reloaded at once.
• Comments ▸ Run comments… — the comment typed on the instrument when the run was started (read from the run's files), and your own note for the run, kept in the run folder as limoncello-run-note.txt (the data files are not touched). Both are shown under the graphs and in Run info.
• Comments ▸ Optics card… — the measured optics of the run of the selected well. The MegaBACE filters and beamsplitters are changed by hand and the run file only records what the run settings said, so the card measures them from the data: how much FAM leaks from Ch2 into the other channels (its fingerprint), which known filter group that matches, whether the green laser was on, off, or switched on mid-run (Ch3/Ch4 dark, then a lasting step), which channel holds the internal standard and its likely dye (ROX, TAMRA, ATTO532), and whether there is an ET-ROX ladder. It also checks two things about the run itself. **Run start:** a run continued after a stop (for example when the SCSI link between the PC and the MegaBACE dropped) gets no new injection, so its DNA reaches the detector early; the card compares the plate's first DNA with fresh runs at the same voltage (about scan 1700 at 9 kV) and warns under 60 % of that. **Run current:** each capillary's current is compared with the plate's, scan by scan, so the pattern all capillaries share (the CTCE temperature cycling, the gradient) cancels out; a capillary is flagged when it is dead (under half the plate's), drops below its own level, or spikes. A capillary that is steadily a little low is not flagged. Each finding can be confirmed or corrected in the card and is kept in library/optics/; Measure again redoes the measurement. Run info lists the card too.
• Comments ▸ Run info… — what the file says about the run: well, scan count, run time, dye order, caller, per-channel signal, current; for .rsd also plate ID, machine, method, laser, filters, dye per channel, and the run conditions (voltage, injection, temperature, PMT). A “Dye order note” appears when the file's dye order differs from the one in use — the first thing to check when traces look channel-swapped. “Temperature cycling” says whether the run was CTCE: a cycled capillary temperature makes the current ripple (every ~100–300 scans, often only in the first part of the run), while a run at one temperature (sequencing, CDCE) only declines in steps — so a CTCE run is recognised even when nothing in its name or comment says so."""),

    ("Files and export", """\
• File ▸ Export sequence (FASTA)… — the called bases per well.
• File ▸ Export base-call peaks (CSV)… (Ctrl+E) — called bases with scan position and quality.
• File ▸ Export trace text (V + µA)… — the raw values of every channel.
• File ▸ Save graph image… — the graphs as PNG, PDF or SVG.
• File ▸ Save settings JSON… / File ▸ Load settings JSON… — your caller setup.
• Every save dialog suggests a name (run_what_date) and opens in the folder you last used for that kind of file.
• Quitting with picked peaks or measured areas that are not saved asks first.
• library/ (beside the program) holds IS marks, calls, corrections, learned standards and your view preferences. Comment files sit beside the data files."""),

    ("Keyboard and mouse", """\
```
  ↓  ↑  ←  →  PgDn  PgUp   page through wells (whole wells with Overlay runs)
  Ctrl+A                   select every sample in the list (not in text boxes)
  Space                    start / stop the auto-tour (not while typing)
  Delete                   hide the selected files from the list
  Home                     reset the view (not while typing)
  Backspace                zoom back (Shift+Backspace: forward; also the
                           mouse's back / forward buttons)
  Alt+← / Alt+→            slide the graph under the mouse one scan
                           (Alt+Shift: ten); Alt+Home resets it
  Ctrl+Z                   undo the last pick or measurement
  R + click                remove that picked peak (or right-click ▸ Remove)
  Enter (Scans boxes)      zoom to the typed scan range
  Ctrl+O                   add a data folder    Ctrl+Q   quit
  drop folders on window   add those runs (dragged from the file manager)
  Ctrl+S                   save the table in use (picks while picking, else auto-genotype)
  Ctrl+Shift+S             save the graph image Ctrl+E   export base-call peaks
  Ctrl+P                   plate map on / off   F5       redraw
  Ctrl+G                   genotype plate (SNP engine)
  Ctrl+R                   review queue; then J / K, 1 2 H N, E / F2,
                           Enter accept, U undo, Esc close
  Ctrl+/                   list of keyboard shortcuts
  Esc / Ctrl+W             close a dialog (F1 in a dialog opens this manual)
  F10 / Alt+letter         open the menus (the underlined letter), arrows to move
  F1                       this manual          F11   full screen / restore
  Ctrl+= / Ctrl+- / Ctrl+0 text larger / smaller / normal (View ▸ Text size;
                           every window and the plot text, never below 9 pt)
  Esc                      cancel a long job, leave full screen, or leave peak picking

  wheel / Ctrl+wheel / Shift+wheel     zoom across / zoom height / pan
  drag (Ctrl+drag while picking)       zoom to a range
  Shift + drag                         slide that graph (alignment)
  middle-drag                          pan
  double-click                         reset the view
  right-click                          the graph menu
```
In this manual: Ctrl+F jumps to the search box; Enter finds the next match.
Help ▸ Keyboard shortcuts… lists all of them in one table; Help ▸ User manual… (F1) opens this manual and Help ▸ About shows the formats and base callers the program serves."""),

    ("When something looks wrong", """\
• **Only one graph although several wells are selected** — raise Graphs in the view bar; the text beside it says how many are selected.
• **Channels look swapped** — the dye order is wrong for that run: Comments ▸ Run info… shows which order is used and where it came from; Comments ▸ Dye order of this run… fixes it for that run.
• **A weak well looks flat** — Y scale: Each graph, or zoom in with Fit Y to view on.
• **The table under the graphs is gone** — the wells on screen have nothing for it; View ▸ Always show table under graphs keeps it.
• **Auto genotyping finds no standard in some wells** — mark a few more wells, spread over different columns, and run Auto genotyping ▸ Semi-automatic standard… again. Check Auto genotyping ▸ Channel roles (standard / sample)… too.
• **Letters on a fragment run** — Base calling ▸ Remove base calls.
• **Clicking does not pick a peak** — picking needs Manual genotyping ▸ Manual peak picking… (the amber banner shows it is on); with Ctrl held the click zooms instead.
• **Where is well H07?** — ▦ Plate shows the plate; click the well.
• **CTCE review: nearly every well is mutant** — if the info panel says "Check: … the standard is not marked", mark the standard (four bands, or all its bands with roles H/X when it has more than four) and open the run again; if the plate's reference is the other homoduplex, press Swap wild type. On a marked plate of mutant tissue (LCM spots) most wells can well be mutant.
• **CTCE review: one or two peaks of a well are wrong** — A adds a peak, R removes one; the rest of the well's peaks stay as they are. W starts the well from no peaks.
• **CTCE review: a small variant is listed "not counted"** — both bands of one of its heteroduplex pairs must stand above their detection floor (the info panel lists the floors for the plate), or its homoduplex must be a quarter of the well. Correct the well with A if you see it."""),
]


def plain_text():
    """The manual as plain text (for tests and for copying out)."""
    out = [TITLE, "=" * len(TITLE), ""]
    for i, (title, body) in enumerate(SECTIONS, 1):
        out += [f"{i}. {title}", body.replace("```\n", "").replace("\n```", ""), ""]
    return "\n".join(out)
