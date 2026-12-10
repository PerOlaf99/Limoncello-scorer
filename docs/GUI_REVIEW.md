# GUI review (2026-12-10) and modernisation plan

Three review agents went through the GUI (`sequence_analyzer.py`, Tkinter +
matplotlib). Each took screenshots on a hidden display and read the code:
1. layout and visual design;
2. buttons, menus and interaction;
3. features and workflow.

A selection of the screenshots is in `docs/gui_review/`. The `before_*` files
show the GUI before step 1, and the `after_step1_*` files after it.

## Verdict (all three agree)

- **The core is good and stays:**
  - the plot mouse handling: wheel zoom at the cursor, box zoom,
    middle-drag pan, Shift-drag alignment;
  - the run and sample list beside the stacked traces;
  - the plate map;
  - the overlay aligned on the standard.
- **It looked old** because of the styling and the controls around that core,
  and because the newer engine work could only be reached from scripts.
- **Stay with Tkinter.** Everything below can be done in it. A move to Qt
  (PySide6) would mean rewriting about 7,800 lines for one user. Consider Qt
  only if rendering many traces gets slow, or if dockable panels become a
  real need.

## Status

| Step | What | State |
|---|---|---|
| 1 | Quick fixes (confirmations, shortcuts, wrapping toolbars, slimmer look) | **done**, `e3628e5` on `main` |
| 2 | One result set: Genotype plate → table, plate map, overlay, export; "2/4" calls; edit history; docked plate map | **started**, branch `gui-step2-wip` |
| 3 | Review: review queue, answer-key comparison, right-click menu, full undo | to do |
| 4 | Scale: project file, background jobs, batch runs, reports | to do |

### Step 1, done (`e3628e5`, tests `tests/test_gui_basics.py`)

- **Confirmations.** Clear folders…, Clear picks / measurements in all
  wells… and Forget learned standard… ask first, with No as the default.
- **Shortcuts:**
  - Ctrl+O add a folder, Ctrl+S save the table in use, Ctrl+Shift+S save the
    graph image, Ctrl+E export the peak table;
  - Ctrl+P plate map, Ctrl+Q quit, F5 redraw;
  - F10 or Alt+letter opens the menus;
  - the shortcuts are shown in the menus and listed in Help ▸ Keyboard
    shortcuts…;
  - Ctrl+Z outside picking no longer opens a dialog.
- **Toolbars wrap onto a second row** on narrow windows (`_wrap_toolbar`). A
  label stays with its box (`_wrap_glue`). The picking bar keeps its buttons
  whole.
- **Look:**
  - the tall banner became a small lime tag in the menu row;
  - the sample list is white, with a lime selection;
  - the empty view says what to do next, and the photo is opt-in
    (View ▸ Photo behind the empty view);
  - the tour interval is in seconds everywhere;
  - plot text is 8/7 pt, and the figure uses the screen's dpi.
- **Left open in step 1:**
  - the `sv-ttk` theme: installing it was not allowed from the agent. Run
    `.venv/bin/pip install sv-ttk`, then add it as an opt-in View option;
    some widgets are still classic Tk, so it should not be the default yet;
  - `tests/test_view_controls.py::test_more_selected_than_graphs_is_said_not_hidden`
    failed already before step 1 ("showing 2 of 4" against "2 of 6 files");
  - the Graphs spinbox was seen to jump from 1 to 12; not reproduced.

### Step 2, started (branch `gui-step2-wip`; not tested yet, not merged)

Already written in `sequence_analyzer.py`:
- **Shared genotype helpers** at module level, used by every view:
  - `genotype_of(row)` and `call_for_genotype(g)` convert between "2/4" and
    the call;
  - `snp_table_row(...)` turns a `snp_genotyping.genotype_plate` row into a
    table row;
  - `GENOTYPE_CHOICES` lists the genotypes the editor offers.
- **Auto genotyping ▸ Genotype plate (SNP engine)… (Ctrl+G)**
  (`genotype_plate_dialog`, `genotype_plate_runs`):
  - pick the runs, the assay ("plate vote" or a template such as REV3L_668)
    and the channels, with an optional dye-overlap matrix;
  - the rows replace that run's rows in `_auto_rows` and the library, and the
    raw engine rows are kept in `_snp_rows[run]` for the overlay;
  - `_keep_edits` carries the operator's corrections over a new run and keeps
    the new engine answer beside them (`engine_call`, `engine_genotype`).

Still to do for step 2:
1. **Table:**
   - add a "genotype" column after "call" (update
     `tests/test_auto_genotype_ui.py::test_the_table_addresses_its_columns_by_name`:
     ispeaks becomes `#13`);
   - tint edited rows.
2. **Editor** (`_auto_edit_call_at` / `_auto_edit_apply`):
   - make the combobox editable, offering `GENOTYPE_CHOICES` plus the calls,
     and set `genotype` and `call` together;
   - keep a `history` list (time, from, to) and `engine_call` /
     `engine_genotype` on the first edit;
   - add a "Revert to engine" button;
   - the IS editor (around `_auto_edit_is_at`) logs to the history too.
3. **Plate map** (`_plate_map_refresh`):
   - class each well from its row (`genotype_of`): 1, 2, 1/2, or a new allele
     in purple with the text "2/4";
   - add a corner mark for edited wells and a red dot for flagged ones;
   - update the legend.
4. **Dock the plate map in the left sidebar**, between Data folders and
   Samples:
   - Ctrl+P toggles it, remembered in the preferences;
   - the run combobox follows the listed runs;
   - `_plate_map_refresh` and `_plate_click` guard on the canvas, not on
     `_plate_win`.
5. **Overlay** (`plate_overlay.PlateOverlay`): add a `rows_for(run)` callback
   that returns `self._snp_rows.get(run)`, so the overlay shows the same calls
   as the table and does not run the engine again with other settings.
6. **Tests:**
   - Genotype plate on a synthetic REV3L plate (see `_rev3l_plate` in
     `tests/test_snp_genotyping.py`) fills the table and the plate map;
   - an edit survives a new Genotype plate;
   - Revert works;
   - the docked map shows "2/4".
7. **Check:**
   - run the GUI tests headless:
     `xvfb-run -a -s "-screen 0 1920x1080x24" .venv/bin/python -m pytest -q`,
     leaving out `test_shift_drag_slides_one_graph` and
     `test_drag_zooms_to_the_dragged_scans` (flaky);
   - take screenshots of a REV3L #668 run (090309Run01, template REV3L_668).

## Report 1: layout and visual design

What works and stays:
- the left list and right plots split, and the plots-over-table split;
- the dense stacked graphs with compact well headers;
- the channel checkboxes coloured like the traces, which act as a legend;
- the colour presets;
- the plate-map grid with a legend and a red outline for wells on screen;
- the status bar, the page label and the persistent view preferences.

Problems found, ranked by impact (S/M/L = effort):
1. Toolbars lost controls on smaller screens (Reset view, Tour, Plate map,
   Align…). **M, done in step 1.**
2. Bare default X11 widgets. A modern ttk theme (sv-ttk or ttkbootstrap)
   gives light and dark in a few lines; check the scale flicker the code
   comment warns about. **S–M, open.**
3. Plot text 6–7 pt and fixed at 100 dpi. **S, done.** Still to do: one
   central matplotlib style (`rcParams`).
4. The neon lime was the loudest thing on screen, and the selection could
   hardly be seen. **S, done.**
5. The title banner wasted about 60 px. **S, done.**
6. A random photo on the empty screen with unreadable text. **S, done**
   (opt-in).
7. Inconsistent spacing; classic `tk.Checkbutton`/`tk.Spinbox` beside ttk.
   Use an 8-px spacing grid and ttk only. **M, open.**
8. No dark mode; colours hard-coded (`#F2F4F7` appears 10+ times). Use one
   palette dict plus a matching matplotlib style. **M, open.**
9. Plot details:
   - the well labels overlap the frame;
   - a µA axis on every graph;
   - a full black box around each plot.

   Put the label inside the plot, hide the top and right spines, show µA on
   the active graph only, and add light gridlines. **S, open.**
10. The plate map as a floating window covering the traces. Dock an 8×12 map
    in the sidebar above a sample table (Well | Run | Call). **M–L, step 2.**

## Report 2: buttons, menus and interaction

Verdict: the plot mouse handling is good. Around it the GUI felt like 2005.

Inventory and problems:
- **File** (11 items): there were no standard shortcuts, and "Clear folders"
  did not ask first. **Fixed in step 1.**
- **View** (about 30 items, 7 submenus): far too long, and almost
  everything is also a toolbar control. The tour unit was seconds in the
  menu and ms in the toolbar (unit fixed). **Still to shorten.**
- **Base calling**: the view modes repeat the View menu. "Clear base calls
  (undo)" was not an undo (renamed "Remove base calls").
- **Manual genotyping**: "Clear picks" wiped every well with no question
  (now asks). Undo exists only here.
- **Auto genotyping**: Forget learned standard did not ask (now asks). CTCE
  is hidden at the bottom.
- **Comments**: an odd name for run metadata (consider "Run").
- **Toolbar row 1 and row 2** duplicate the View menu. The mouse help is only
  in the tiny ⓘ tooltip.
- **Keys**: none of the standard ones, F10 and Alt+letter did nothing.
  **Fixed in step 1.**
- **Plot mouse**: right-click only resets the zoom; there is no context menu
  and no zoom history.

Top suggestions:
1. Keyboard-reachable menus with shortcuts shown. **Done.**
2. **Undo/redo for the whole session** (Ctrl+Z / Ctrl+Shift+Z / Ctrl+Y). It
   should cover alignment drags, Clear picks, Hide selected, Forget standard
   and call edits. **M, step 3.**
3. **A right-click context menu on the plots:**
   - on a peak: Pick, Remove pick, Mark as IS, Tag duplex, Copy scan/height,
     Align this graph, Reset this graph;
   - on empty space: Reset view, Zoom back, Save image.

   It retires "hold R + click". **M, step 3.**
4. Confirm before destructive actions, or undo them with a toast. **S, done**
   (confirmations).
5. **Non-blocking toasts or a status area** instead of message boxes (36
   showinfo, 22 showerror). Report-type output ("Marked IS wells…") belongs
   in a table panel. **M, step 4.**
6. **A command palette (Ctrl+K)**: a fuzzy search over about 80 commands.
   **M.**
7. **Remove the duplicates and shorten View.** The toolbar becomes the one
   place for view state; View keeps modes and panels. **S–M.**
8. **Zoom history:** Back/Forward (Alt+← / Backspace, mouse buttons 8/9),
   with toolbar arrows. **S.**
9. **Safer picking:**
   - a click picked a 10 V G-channel point beside a 20,000 V blue peak
     (`docs/gui_review/picking_wrong_channel_pick.png`);
   - show on hover the peak a click would take (a snap preview);
   - lock the channel from the picking bar.

   **M.**
10. **Progress for long jobs:** a status-bar progress bar with a Cancel
    button (Esc is a hidden cancel today), and short status texts. **S,
    step 4.**

Found broken or inconsistent:
- the menu-keyboard issues (fixed);
- the Ctrl+Z dialog (fixed);
- the cut-off buttons (fixed);
- right-click while picking leaves a hover readout on screen (open).

## Report 3: features and workflow

Verdict: the plate-centred review workflow is the biggest gain, more than new
viewing features.

The workflow before step 2 (✗ = the user leaves the GUI or repeats work):
1. File ▸ Add data folder, one folder at a time.
2. Set the dye order and channel roles per run.
3. Mark the standard in a few wells (saved to `library/`).
4. Auto genotyping ▸ Auto-genotype sample window uses
   `genotyping.auto_genotype` and only the selected wells.
5. Review in the table under the traces; double-click to change a call; the
   plate map shows the calls.
6. ✗ View ▸ Plate overlay runs a **different** engine
   (`snp_genotyping.genotype_plate`). Its calls never reached the table, plate
   map or export (`docs/gui_review/overlay_calls_not_shared.png` against
   `platemap_empty_after_overlay.png`).
7. ✗ Comparing with Per's answer keys, MF scoring and the REV3L benchmarks
   are scripts only (`tools/genotyping_qc/`).
8. ✗ Save table works; the HTML QC report (`scorer.py qc`) is CLI only.
9. ✗ Each plate repeats steps 2–8; long jobs freeze the window.

Engine features the GUI could not reach:
- `genotype_plate` as the caller of record (step 2);
- `template=` placement (step 2);
- alleles 3/4 and the "2/4" genotype: `scorer.CALLS` cannot hold them
  (step 2);
- `matrix="peaks"` for genotyping (step 2 dialog);
- flags you can filter on;
- the mutant-fraction engines in `mf_harness.py`;
- `scorer.html_report` and the answer-key scoring.

Top improvements, ranked:
1. **One engine, one result set.** **M, step 2.**
2. **Review queue:**
   - a filterable list: no-call, flags, low confidence, disagrees with a key
     or another run;
   - J/K for next/previous, 1/2/3/4/H/N to set a call, Enter to accept, U to
     undo;
   - each well opens zoomed on its standard window, with the plate's median
     trace of the same call drawn faintly behind.

   **M, step 3.**
3. **The plate map as the hub:** marks for flagged and edited wells, shading
   by confidence, a filter bar, "2/4" labels, and right-click to call or set
   the IS. **S–M, step 2/3.**
4. **Audit trail:** keep the engine call, old and new value, time and a note;
   "show only edited"; "revert to engine". **S, step 2.**
5. **A project/session file** with the runs, assay, channel roles, template,
   edits and view; autosave, and reopen where you left off. **M, step 4.**
6. **Compare with an answer key in the GUI:** import a CSV/XLSX, show a ✓/✗
   column and the agreement %, and put ✗ wells in the review queue. **M,
   step 3.**
7. **Batch over many runs:** a queue of folders with an assay per run, in the
   background with progress and Cancel, plus a summary grid. **M, step 4.**
8. **Assay/allele editor:** edit a `Template`'s band proportions, window,
   channels, alleles and het pairs; "Learn from marked wells" saves a new
   assay. **M.**
9. **Reports:** one-button HTML/PDF (plate map, call counts, flagged wells
   with thumbnails, edit log, engine version and settings), and an XLSX with
   a sheet per plate. **S–M, step 4.**
10. **A mutant-fraction view:** pick an MF engine per plate and show MF ± SD
    with a dilution-curve plot. **M.**

Smaller items:
- a side-by-side strip of 2–4 wells on a standard-aligned axis (**S**);
- a guided step bar (Open → Assay → Check IS → Genotype → Review → Report)
  (**S**).

Ideas for later:
- **A review queue ranked by how likely Per is to change a call**, learned
  from his corrections (the library already logs engine against edited). It
  ranks only, never auto-accepts; check it on held-out plates.
- **A shareable, self-contained HTML report** with interactive traces. Keep
  the file small by downsampling around the standard window, and freeze the
  engine version in the report.
- **A watch folder** that genotypes new runs as they arrive. This only pays
  off if new runs keep coming.
