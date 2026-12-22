# SPDX-License-Identifier: PolyForm-Noncommercial-1.0.0
"""Film the browser demo into docs/wall.gif. Needs playwright and Pillow."""

import base64
import io
from pathlib import Path

from PIL import Image
from playwright.sync_api import sync_playwright

root = Path(__file__).parent.parent
with sync_playwright() as p:
    page = p.chromium.launch().new_page()
    page.goto((root / "demo/index.html").as_uri())
    page.evaluate("paused = true; seed = 3; start(); while (wall.slid < 6) wall.step(); wall.events.length = 0")
    shots = []
    for _ in range(84):
        url = page.evaluate("""() => { for (let i = 0; i < 4; i++) wall.step();
            for (const e of wall.events) if (e.kind === 'slide') tracks.push(e);
            wall.events.length = 0; drawWall(); return $('wall').toDataURL('image/png') }""")
        shots.append(Image.open(io.BytesIO(base64.b64decode(url.split(",")[1]))).convert("RGB").resize((340, 340), Image.LANCZOS))
palette = shots[0].quantize(28)
frames = [s.quantize(palette=palette, dither=Image.Dither.NONE) for s in shots]
frames[0].save(root / "docs/wall.gif", save_all=True, append_images=frames[1:], duration=80, loop=0, optimize=False)
