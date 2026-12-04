from camoufox.sync_api import Camoufox
import pathlib
src = pathlib.Path("demo/out3/report.html").resolve()
out = pathlib.Path("demo/out4/fig_report.png").resolve()
with Camoufox(headless=True, viewport={"width": 1100, "height": 1400}) as b:
    p = b.new_page()
    p.goto(src.as_uri())
    p.wait_for_timeout(1200)
    p.screenshot(path=str(out), full_page=False)
print("saved", out, out.stat().st_size)
