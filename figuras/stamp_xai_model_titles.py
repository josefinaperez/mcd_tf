import os
from PIL import Image, ImageDraw, ImageFont
from PIL.PngImagePlugin import PngInfo

DIR = "docs/informe/figuras"
FLAG = "xai_model_stamped"

CORREGIDO = "Modelo corregido (target-group · Random Forest)"
UNIFORME  = "Modelo uniforme (espacialmente restringido · MaxEnt)"
TARGETS = {
    "fig_5-10_shap_corregido.png": CORREGIDO, "fig_5-10_shap_uniforme.png": UNIFORME,
    "fig_5-11_pdp_corregido.png":  CORREGIDO, "fig_5-11_pdp_uniforme.png":  UNIFORME,
    "fig_5-12_lime_corregido.png": CORREGIDO, "fig_5-12_lime_uniforme.png": UNIFORME,
}

FONT_CANDIDATES = [
    "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    "/System/Library/Fonts/Supplemental/Arial.ttf",
    "/Library/Fonts/Arial.ttf",
    "/System/Library/Fonts/Helvetica.ttc",
]

def load_font(size):
    for p in FONT_CANDIDATES:
        if os.path.exists(p):
            return ImageFont.truetype(p, size), os.path.basename(p)
    return ImageFont.load_default(), "default"

def stamp(path, title):
    img = Image.open(path)
    if img.info.get(FLAG):
        print(f"  skip (ya estampado): {os.path.basename(path)}")
        return
    img = img.convert("RGB")
    W, H = img.size
    fs = max(26, round(W * 0.024))
    band = round(fs * 1.95)
    font, used = load_font(fs)

    out = Image.new("RGB", (W, H + band), "white")
    out.paste(img, (0, band))
    draw = ImageDraw.Draw(out)
    bbox = draw.textbbox((0, 0), title, font=font)
    tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
    draw.text(((W - tw) / 2 - bbox[0], (band - th) / 2 - bbox[1]),
              title, fill="#1A1A1A", font=font)
    draw.line([(0, band - 1), (W, band - 1)], fill="#CCCCCC", width=1)

    meta = PngInfo()
    meta.add_text(FLAG, title)
    out.save(path, pnginfo=meta)
    print(f"  OK [{used}]: {os.path.basename(path)} -> \"{title}\"")

if __name__ == "__main__":
    print("Estampando título de modelo en figuras XAI...")
    for fn, title in TARGETS.items():
        p = os.path.join(DIR, fn)
        if os.path.exists(p):
            stamp(p, title)
        else:
            print(f"  falta: {fn}")
    print("Listo.")
