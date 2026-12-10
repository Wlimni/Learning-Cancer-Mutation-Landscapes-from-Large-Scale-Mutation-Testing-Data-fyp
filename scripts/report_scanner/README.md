# Phone report scanner

Scan a report directly on the laptop or send it from a phone using the QR code.
The editor accepts manually entered findings or a scanned draft.
Both paths use the same lookup as the
[Phase 3 notebook](../../notebooks/03_lookup_tool/03_phase3_lookup_tool.ipynb).

1. Set up the Python environment and local [GENIE data](../../data/README.md).
   Install the scanner dependencies from the repository root.

   ```sh
   .venv/bin/python -m pip install -r scripts/report_scanner/requirements.txt
   brew install poppler tesseract
   ```

   On systems without Homebrew, install Poppler (`pdftotext` and `pdftoppm`)
   and Tesseract using the system package manager.

2. Connect the laptop and phone to the same trusted Wi-Fi, then start the
   app from the repository root.

   ```sh
   .venv/bin/python -m scripts.report_scanner.app
   ```

   Open **http://127.0.0.1:5050** on the laptop. If you started the app
   with `--port 5057`, open **http://127.0.0.1:5057** instead. Open the
   Flask URL, since the HTML file and VS Code Live Server do not provide
   the lookup API.

   The root page uses a split editor and preview. Add `/workflow` to the
   Flask URL for the light workspace with **Import**, **Enter findings**,
   and **Report** tabs. The **Report** tab becomes available after a
   successful lookup and opens with the preview and **Export PDF**. Both
   URLs share the same session on a given port. Start separate app instances
   on different ports to compare them with independent inputs and results.

   Enter the cancer type and findings in the **Enter findings** tab. Gene
   suggestions come from the local GENIE panel coverage tables. To import
   instead, open **Import**, choose a PDF, JPEG, PNG or HEIC (including a saved
   screenshot), and click **Scan report**. To use a phone, scan the QR code
   under **From your phone** in the same tab.
   If the QR opens the wrong address, rerun with
   `--phone-host <laptop-Wi-Fi-IPv4>`. Use `--port` if 5050 is in use.

3. On the phone page, take a photo or choose a PDF or image. The phone uploads it after you confirm.
   With either upload method, check the extracted gene names, variants and
   categories on the laptop. Correct
   anything the extraction missed. Enter the exact GENIE cancer type,
   then choose **Run GENIE lookup**.

The demo parser is tuned to the photographed layout. PDF text is used
first, with OCR for images and for PDFs whose text produces no findings.
The scanner reads up to four PDF pages. HEIC photos can be read on macOS.
Keep MSI, TMB and VAF as report context. Enter an exact protein change
as `TP53 R273H`, a directional copy-number call as `CYP2D6 LOSS`, or
a bare gene to query the curated gene-level feature. Use `ATP1A1_fusion`
for a curated fusion feature if needed.

The QR link expires after 15 minutes and accepts one successful upload.
The review and results are available only at the laptop loopback address.
Uploads are temporary and session state is cleared when the laptop starts
a new session or exits. The phone connection uses local HTTP. Use a
synthetic demo report for presentations and keep real reports under the
ignored `data/reports/` folder. This app is intended for a local demo.

Results show observed combinations separately from gene-level Phase 2
evidence. **Other cancer types** compares identical combinations using
observed counts divided by jointly tested patients in each cancer.
It lists other cancer types that meet **Min. patients** and have a higher
observed frequency, or that meet the threshold when the selected cohort
has no jointly tested patients. Zero observed with coverage is shown as
0%. A small cohort has fewer than 100 jointly tested patients.
Differences are descriptive and are not tested for statistical significance.

The preview and PDF show up to 200 rows in each combination table and give
the total. If the search finds too many combinations or comparisons,
increase **Min. patients** and run the lookup again. The selected cancer's
results remain available when only the cross-cancer section exceeds its limit.

Run scanner tests with `.venv/bin/python -m unittest discover -s tests -v`.


After a lookup, the report preview is laid out on A4 pages. Tables that
continue onto another page repeat their column headings. **Export PDF**
prints those same pages, including the summary and the displayed results.
Select **Save as PDF** in the print dialog. The reset action is labelled
**New lookup** in the tabbed workspace and **New** in the split editor.
