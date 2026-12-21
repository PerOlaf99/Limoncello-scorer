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
| 2 | One result set: Genotype plate → table, plate map, overlay, export; "2/4" calls; edit history; docked plate map | **done on branch `gui-step2-wip`** (tests `tests/test_one_result_set.py`); check on a real #668 run, then merge |
| 3 | Review: review queue, answer-key comparison, right-click menu, full undo | **started 2026-12-21**: zoom back / forward, the graph menu and the review queue done (below); answer key, session-wide undo to do |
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
  - the empty view says what to do next; the nature photo behind it is on
    by default again (Per liked it; View ▸ Photo behind the empty view turns
    it off), with the same hint on top;
  - the tour interval is in seconds everywhere;
  - plot text is 8/7 pt, and the figure uses the screen's dpi.
- **Left open in step 1:**
  - the `sv-ttk` theme: installing it was not allowed from the agent. Run
    `.venv/bin/pip install sv-ttk`, then add it as an opt-in View option;
    some widgets are still classic Tk, so it should not be the default yet;
  - `tests/test_view_controls.py::test_more_selected_than_graphs_is_said_not_hidden`
    failed already before step 1 ("showing 2 of 4" against "2 of 6 files");
  - the Graphs spinbox was seen to jump from 1 to 12; not reproduced.

### Step 2, done on branch `gui-step2-wip` (not merged yet)

**Genotype plate (SNP engine)… (Ctrl+G)** (`genotype_plate_dialog`,
`genotype_plate_runs`):
- pick the runs, the assay ("plate vote" or a template such as REV3L_668)
  and the channels, with an optional dye-overlap matrix;
- the rows replace that run's rows in the table and the library; the raw
  engine rows are kept in `_snp_rows[run]` for the overlay;
- `_keep_edits` keeps the operator's corrections over a new run, with the
  new engine answer beside them (`engine_call`, `engine_genotype`).

**Shared helpers** (module level in `sequence_analyzer.py`):
`genotype_of`, `call_for_genotype`, `snp_table_row`, `plate_class`
(hom1 / hom2 / het / new allele / no-call), `is_edited`, `record_edit`,
`history_text`, `export_rows`.

**Table:** a "genotype" column after "call" (ispeaks is now `#13`); rows
you corrected are pale yellow, flagged rows red text.

**Editor** (double-click the call or the genotype):
- the box is editable: type `2/4`, `4`, `1/2`… or pick a call; `4/2` is
  stored as `2/4`, `2/2` as `2`;
- an optional note;
- the first change keeps the engine's answer (`engine_call`,
  `engine_genotype`); every change goes into `history` (time, what, from,
  to, note);
- **Revert to engine** puts the engine's answer back; the history keeps both
  steps;
- the IS editor logs a "standard" entry in the same history;
- Save writes `genotype`, `engine_call`, `engine_genotype` and the history
  as one readable cell (`export_rows`).

**Plate map, docked in the sidebar** between Data folders and Samples:
- Ctrl+P, View ▸ Plate map (a tick box) and the ▦ button open and close it;
  open or closed is remembered (`plate_map_docked` in prefs);
- the run box lists the runs in play and follows the wells on screen;
- wells: 1 blue, 2 orange, 1/2 green, a new allele purple with its genotype
  ("2/4"), no-call grey;
- marks: a black corner = your correction, a red dot = flagged, a red
  outline = on screen;
- the old floating window is gone; `show_plate_map()` opens the dock.

**Overlay:** `PlateOverlay(rows_for=, calls_for=)`. It draws the engine rows
the table already has (no second engine run with other settings), coloured
by the table's answer, corrections and "2/4" included. An open overlay
recolours after an edit and redraws after a new Genotype plate.

**Tests:** `tests/test_one_result_set.py` (11) runs on the bundled M13
traces with a stand-in engine, so it needs no data disk. It covers the
genotype column, edit + history + library, revert, an edit surviving a re-run,
the docked map (Ctrl+P, pref, "2/4", corner and flag marks), the overlay
sharing rows and calls, and the CSV export. Full suite on the home PC:
everything passes except the known flaky drag tests.

Still to do before merging:
- run Genotype plate on a real REV3L #668 run (090309Run01, template
  REV3L_668) on the work PC: check the table, map and overlay agree, and
  take screenshots;
- maybe a test with the real engine on a synthetic REV3L plate
  (`_rev3l_plate` in `tests/test_snp_genotyping.py`); it needs the plate
  written as trace files.

### Second review (2026-12-11): three agents, fixes done on `gui-step2-wip`

Three review agents looked at code health, menus/layout/fonts, and
features/files/shortcuts. Done the same day (tests in
`tests/test_one_result_set.py`, `tests/test_plate_overlay.py`,
`tests/test_gui_fragment_sizing.py`):

Bugs in step 2:
- both engines go through one funnel, `_adopt_results`: Auto-genotype
  sample window used to overwrite corrections on disk;
- Save writes what the table shows (`_geno_rows`, library + session), also
  after a restart;
- the on-screen rows stay highlighted after an edit;
- the overlay recolours after an edit without re-plotting, so its zoom stays.

Data loss and wrong behaviour:
- quitting with unsaved picked peaks or areas asks Yes / No / Cancel;
- Ctrl+S vs Ctrl+Shift+S go by the Shift key, so Caps Lock no longer saves
  the image; Ctrl+O works with Caps Lock;
- File ▸ Export base-call peaks (CSV)… (Ctrl+E) says what it exports;
  Exit is now Quit; Auto genotyping ▸ Save genotyping table… (Ctrl+S);
- fragment sizing runs first and then offers to save (Cancel no longer
  discards the run);
- one save dialog, `_ask_save(kind, …)`, for all 11 exports: it suggests
  `<run>_<kind>_<date>`, opens in the folder last used for that kind and
  remembers the format (`save_dirs`, `save_ext` in prefs); write errors are
  shown; base-call peaks CSV is utf-8-sig; trace text writes every channel;
- the user manual describes Genotype plate, Ctrl+G, the docked map, the
  genotype column, corrections and the new save behaviour.

Scrollbars and layout:
- the sidebar is a vertical Panedwindow (Data folders | plate map |
  Samples) with draggable dividers; at 960×640 the Samples list keeps ~5 rows
  with the map open;
- Samples and Data folders lists have vertical scrollbars;
- genotyping, pick and CTCE tables have both scrollbars (`_scrolled`) and
  grow with the divider;
- settings dialog: slider values shown, wheel scrolls, Apply / Close always
  in view, Esc closes;
- scrollbars in Genotype plate runs, Help contents, Ladder manager, Run
  comments, Dye-overlap matrix;
- default window fits the screen; minimum 960×640.

Third batch, same day (tests `tests/test_gui_coherence.py`):
- Space starts / stops the tour anywhere in the main window, and Home resets
  the view, but neither while typing in a text field (`_typing`);
- every dialog closes with Esc or Ctrl+W through its own close action (the
  settings window still only hides); F1 in a dialog opens the manual;
  Ctrl+S saves in the CTCE and run-comment windows (`_dialog_close_key`);
- Show hidden (Samples list) brings hidden wells back; the count is shown;
- View ▸ Wrap rows ticks the real setting (no stale tick);
- plate overlay: wheel / Ctrl+wheel / Shift+wheel zoom and pan, double-click
  resets;
- names: Base-call everywhere, "standard" instead of "IS" in menu items
  (Mark standard in shown wells, Show marked standard wells…),
  Semi-automatic, About text;
- new menu items for things the engines could do: Auto genotyping ▸ Library
  contents…, Base calling ▸ QC report of selected wells… (`scorer.well_qc`,
  HTML opens in the browser), Fragment analysis ▸ Sized peaks table…
  (sortable, ladder bands on request, warnings listed, double-click shows
  the well), installed parts in Help ▸ About (`environment_report`), and
  the leftover crosstalk with / without the matrix in the dye-overlap window
  (`spectral.leftover_crosstalk`, also used by `matrix_check.py`);
- hand-picked peaks get a call: a "call" column in the pick table and in the
  saved peaks (`scorer.score_rows`), plus an HTML report (one genotype per
  well) as a save option;
- Help ▸ Keyboard shortcuts (Ctrl+/) lists the hidden gestures too; the
  manual's key table was brought in line;
- paging: `_tight_layout` remembers the margins per grid / window size /
  tick-label width (page change 1.56 s → 1.09 s with 12 graphs on the home
  PC; cached margins within tight_layout's own run-to-run spread), and held
  arrow keys draw once where paging stops (`_request_redraw`).

Not changed on purpose: Genotype plate and Auto-genotype sample window stay
two commands (two engines: plate vote / templates vs a standard learned from
marks); they now share one result set, and the manual says when to use which.

Still open from the second review (reports kept in the session scratchpad;
summary here):
- **speed:** blit cursors and decimate traces on wheel / hover (~0.35 s per
  frame now); reuse the axes between pages (the rest of the 1.1 s);
- **shortcuts:** Ctrl+F find well, Ctrl+C copy table rows, F2 edit a call,
  click-to-sort in the genotyping table; settle Alt+← (slides a graph)
  before step 3 uses it for zoom back;
- **files:** remember Data folders between sessions, Open recent; one File
  menu with an Export submenu (the zenity folder picker no longer blocks
  the window: done 2026-12-13);
- **readability** (type scale, 9 pt floor, system font, View ▸ Text size,
  Treeview rows from the font: done 2026-12-18, see `textsize.py`; the
  `clam` / `sv-ttk` theme is still open): one type scale with a 9 pt floor (plate map and some plot
  labels are 6–8 pt), system font instead of hard-coded DejaVu Sans,
  View ▸ Text size (Ctrl+= / Ctrl+− / Ctrl+0), Treeview row height from the
  font; try the `clam` theme now, `sv-ttk` later as opt-in (install it in
  `~/.venvs/limoncello` at home);
- **menus:** proposed tree with Edit and Run menus, View cut from 34 to ~14
  entries; on/off modes as check items; move Export library for ML to File;
- **tidy-up:** `_select_in_list` for 8 copies of the select-and-redraw block,
  merge `_grab_soon` / `_grab_when_viewable`, one colour table for plate map
  and overlay, dead code (`library_show`, `_help_parts`,
  `_gen_std_batch_progress`, `force=` on `_plate_map_refresh`, the
  `BASECALLER_VERSIONS` import);
- **tidy-up (dead code):** `library_show` is now used; the rest above stays.

### Fourth batch (2026-12-13), from Per testing the window

- **Colors box** was too narrow: "Seq ET primer (A·C·T·G)" was cut off on the
  right. It is now as wide as the longest scheme name. Ch5+ switches (files
  with more than 4 channels) used to be packed in front of "Channels:"; they
  now sit after Ch4 and wrap with the bar (`_wrap_hidden` in `_wrap_toolbar`).
- **Smooth ▾** next to Baseline (also View ▸ Smoothing / Smoothing method):
  Savitzky-Golay (default), Moving average, Gaussian, Median; window 3–31
  scans (7). `analyzer_core.smooth_display`, applied before the baseline in
  `_with_baseline`, so it is display and drag areas only; base calling and
  genotyping read the unsmoothed trace. Saved in prefs `view.smooth*`.
- **Add data folder** (zenity) used to block the main loop for up to 30 min:
  the window froze, and a Quit clicked meanwhile fired right after a folder
  was picked. Now `Popen` + `after` polling (`_pick_folders(done)`); a second
  Ctrl+O only beeps; Quit closes the picker (`_close_folder_picker`).
- **Run colours** in the left lists: each opened run gets its own pale tint
  (`RUN_TINTS`, 8, round again), its files in Samples share it; text colour
  still shows the file type. Unopened runs stay white. Remove all restarts
  the colours.
- Empty view: the nature photo is on by default again (Per liked it).
- Tests: `tests/test_gui_coherence.py` (smoothing, Colors box / Ch5, folder
  picker pick / quit / cancel with a fake zenity, run colours).

### Step 3, first part (2026-12-21): zoom history and the graph menu

Tests `tests/test_zoom_history.py` (9).
- **Zoom back / forward:** Backspace / Shift+Backspace, the mouse's back /
  forward buttons (8 / 9), View ▸ Zoom back / Zoom forward, and the graph
  menu. Up to 50 views (`ZOOM_HISTORY`). A view is kept as the reference-scan
  window + the Y fraction (`_view_state`), so it survives a redraw, a page
  change or a re-alignment. A burst of wheel steps, one scroll-bar drag or a
  Shift+wheel pan within 0.8 s is one step (`_remember_view(kind)`); box
  zoom, the Scans box, Reset, a middle-drag pan are one step each. A new zoom
  after going back drops the forward steps. Backspace does nothing while a
  text field has focus.
- **Alt+← stays with alignment** (nudge the graph under the mouse), as
  before; the review's question "settle Alt+←" is settled that way.
- **Right-click on a graph opens a menu** (`_plot_menu_items`, a list the
  tests read; `_plot_context_menu` pops it up) instead of resetting the
  view: a header with run/well, scan and height; while picking, Pick the
  peak here / Remove the pick here (`_gen_pick_at`, shared with the click
  and with R+click, which still works); Zoom back / forward / in here,
  Reset view (greyed when there is nothing to do); Copy scan and height
  (tab-separated, with run/well); Reset this graph's alignment when it is
  shifted; Save graph image…. The picking hover readout is hidden when the
  menu opens (the old "readout left on screen" bug). Right-click on a scroll
  bar still resets.
- Manual, Keyboard shortcuts list, ⓘ tooltip and the Reset view tooltip say
  so.

**Review queue** (Auto genotyping ▸ Review queue…, Ctrl+R; tests
`tests/test_review_queue.py`, 6):
- a strip above the genotyping table (`_rq_build_strip`), no new window;
  filters `REVIEW_FILTERS`: To check (no-call / flagged / new allele and
  not answered, the default), No-call, Flagged, New allele, Not reviewed,
  Edited, All (`in_review`, `review_reasons`, module level);
- the list of (run, well) is fixed when the queue starts or the filter
  changes, so an answered well does not vanish under the cursor;
- each well goes to the top of the graphs (`_show_geno_row`, the old
  `_geno_row_select` navigation), zoomed on its standard ±60 % of its span,
  its row marked; the strip says n of N, done count, call and why;
- keys (`_rq_key`, window-level, not while typing, not in dialogs, Enter
  left to the folder / file lists): J / K, 1 / 2 / H / N (`REVIEW_KEYS`), E
  or F2 the full editor, Enter accept, U undo (a stack of row snapshots,
  `_REVIEW_FIELDS`), Esc close;
- a set call is a correction as before (`record_edit`, yellow, history,
  library `label_source` "edited"); Enter adds an "accepted" history entry
  and `reviewed` (time), library `label_source` "reviewed"; `_keep_edits`
  keeps `reviewed` over a re-run when the engine's answer is unchanged.

**Bug found on the way:** `_scrolled` grids a widget into a container
frame created after it (the genotyping table: tree child of the table
frame, gridded into `box`), so the container sat above the tree in the
stacking order and **hid every row and heading** (seen under xvfb; check
on the real screen whether the table was empty for you). `_scrolled` now
lifts the widget over its container.

Still in step 3: answer-key ✓/✗ in the GUI (and as a queue filter),
session-wide undo / redo, Mark as standard from the graph menu, the
plate's median trace of the same call drawn behind the queued well.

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
