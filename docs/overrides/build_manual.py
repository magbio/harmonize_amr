"""Build the downloadable manual from the rendered Markdown pages."""

import logging
import os
import shutil
import subprocess
from pathlib import Path, PureWindowsPath
from tempfile import TemporaryDirectory

from mkdocs.exceptions import PluginError


log = logging.getLogger("mkdocs.harmonize_amr")
MANUAL_PDF = "harmonizeamr-manual.pdf"


def on_config(config):
    version_file = Path(config.config_file_path).with_name("VERSION")
    version = version_file.read_text(encoding="utf-8").strip()
    if not version:
        raise PluginError(f"Could not read the HarmonizeAMR version from {version_file}")
    config.extra["manual_version"] = version
    config.extra["manual_pdf"] = MANUAL_PDF


def on_nav(nav, **_):
    global manual_nav
    manual_nav = nav


def on_env(env, **_):
    global manual_template
    manual_template = env.get_template("print/manual.html")


def find_browser():
    configured = os.environ.get("HARMONIZE_AMR_DOCS_CHROME")
    if configured:
        if browser := shutil.which(configured):
            return browser
        raise PluginError(f"HARMONIZE_AMR_DOCS_CHROME is not executable: {configured}")

    for candidate in (
        "google-chrome", "google-chrome-stable", "chromium", "chromium-browser",
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/mnt/c/Program Files/Google/Chrome/Application/chrome.exe",
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
    ):
        if browser := shutil.which(candidate):
            return browser

    raise PluginError("Install Chrome or Chromium to build the PDF, or set HARMONIZE_AMR_DOCS_CHROME to its executable.")


def print_pdf(browser, document, pdf):
    profile = document.parent / "profile"
    if browser.lower().endswith(".exe") and os.name != "nt":
        # A Windows browser launched from WSL needs Windows paths for both inputs and outputs.
        def browser_path(path):
            return subprocess.check_output(["wslpath", "-w", str(path)], text=True).strip()

        document_url = PureWindowsPath(browser_path(document)).as_uri()
        pdf_path = browser_path(pdf)
        profile_path = browser_path(profile)
    else:
        document_url = document.as_uri()
        pdf_path = str(pdf)
        profile_path = str(profile)

    try:
        result = subprocess.run(
            [browser, "--headless", "--disable-gpu", "--disable-background-networking",
             "--no-first-run", "--host-resolver-rules=MAP * ~NOTFOUND",
             "--no-pdf-header-footer", "--virtual-time-budget=12000",
             f"--user-data-dir={profile_path}", f"--print-to-pdf={pdf_path}", document_url],
            capture_output=True, text=True, timeout=120,
        )
    except (OSError, subprocess.TimeoutExpired) as error:
        raise PluginError(f"Could not print the HarmonizeAMR manual with {browser}: {error}") from error

    if result.returncode or not pdf.is_file():
        raise PluginError(f"Chrome did not create the HarmonizeAMR manual PDF.\n{result.stderr.strip()}")
    with pdf.open("rb") as output:
        if output.read(5) != b"%PDF-":
            raise PluginError("Chrome returned an invalid HarmonizeAMR manual PDF.")


def on_post_build(config):
    site = Path(config.site_dir)

    if any(page.content is None for page in manual_nav.pages):
        return  # A dirty preview build only has the pages edited since the full build.

    browser = find_browser()
    with TemporaryDirectory(prefix="harmonizeamr-manual-") as temporary:
        stage = Path(temporary)
        # Limit the print workspace to documentation assets and the generated book.
        shutil.copytree(Path(config.docs_dir) / "assets", stage / "assets")
        shutil.copytree(Path(config.docs_dir) / "images", stage / "images")
        shutil.copytree(Path(config.docs_dir) / "stylesheets", stage / "stylesheets")
        document = stage / "manual.html"
        document.write_text(manual_template.render(config=config, nav=manual_nav), encoding="utf-8")
        pdf = stage / MANUAL_PDF
        print_pdf(browser, document, pdf)
        shutil.copyfile(pdf, site / MANUAL_PDF)
    log.info("Generated the complete HarmonizeAMR manual at %s", site / MANUAL_PDF)
