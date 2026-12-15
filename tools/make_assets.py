#!/usr/bin/env python3
"""Gera assets/print.png e assets/demo.gif (820x460) com PIL.

Cena: o analisador de bancada (caixa verde-escuro, visor, botões) com a
fita de sequenciamento de papel saindo pela fenda, bases coloridas da
sequência fictícia exemplo_alfa e os dados reais da demo (GC 42,6%,
ORF 4-48, MAKGSDREFGHIGK*, alinhamento score 104 / 98,1%).
O GIF anima a fita saindo: a cada quadro, mais bases são impressas.
"""
import os

from PIL import Image, ImageDraw, ImageFont

RAIZ = os.path.join(os.path.dirname(__file__), "..")
LARG, ALT = 820, 460
SEQ = "TTTATGGCTAAAGGTTCTGATCGTGAATTTGGCCATATCGGTAAATAAGGGCCC"
CORES = {"A": (30, 122, 60), "C": (29, 78, 137), "G": (138, 93, 0), "T": (160, 44, 29)}
FUNDOS = {"A": (223, 242, 226), "C": (221, 233, 247), "G": (251, 238, 203), "T": (249, 222, 216)}


def fonte(tamanho, negrito=False, mono=False):
    candidatos = []
    if mono:
        candidatos = ["/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf"
                      if negrito else "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf"]
    elif negrito:
        candidatos = ["/usr/share/fonts/truetype/dejavu/DejaVuSerif-Bold.ttf",
                      "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"]
    else:
        candidatos = ["/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
                      "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"]
    for caminho in candidatos:
        if os.path.exists(caminho):
            return ImageFont.truetype(caminho, tamanho)
    return ImageFont.load_default()


def cena(n_bases):
    """Um quadro: analisador + fita com as primeiras n_bases impressas."""
    img = Image.new("RGB", (LARG, ALT), (122, 90, 55))
    d = ImageDraw.Draw(img)
    # Bancada de madeira: pranchas.
    for x in range(0, LARG, 140):
        d.line([(x, 0), (x, ALT)], fill=(105, 76, 44), width=3)
    d.rectangle([0, ALT - 46, LARG, ALT], fill=(95, 69, 37))

    # ---- analisador (caixa de metal verde-escuro) ----
    d.rounded_rectangle([36, 34, 452, 300], radius=18, fill=(23, 89, 76),
                        outline=(11, 41, 34), width=4)
    d.line([(52, 48), (436, 48)], fill=(70, 140, 122), width=3)
    for cx, cy in [(56, 54), (432, 54), (56, 280), (432, 280)]:
        d.ellipse([cx - 7, cy - 7, cx + 7, cy + 7], fill=(180, 198, 188),
                  outline=(11, 41, 34), width=2)
        d.line([(cx - 4, cy + 3), (cx + 4, cy - 3)], fill=(64, 85, 76), width=2)
    # Placa de latão.
    d.rounded_rectangle([64, 62, 300, 92], radius=4, fill=(216, 196, 140),
                        outline=(138, 116, 60), width=2)
    d.text((182, 77), "ARA 919 · BANCADA LOCAL", font=fonte(14, True),
           fill=(58, 47, 20), anchor="mm")
    d.text((64, 104), "Biologia Computacional", font=fonte(27), fill=(232, 243, 238))
    d.text((64, 138), "genomas, proteínas e vida em dados",
           font=fonte(14), fill=(188, 216, 205))
    # Visor.
    d.rounded_rectangle([64, 166, 330, 262], radius=10, fill=(10, 31, 26),
                        outline=(44, 107, 92), width=3)
    d.text((80, 180), "VISOR · EXEMPLO_ALFA (FICTÍCIO)", font=fonte(11, mono=True),
           fill=(79, 174, 140))
    d.text((80, 198), "GC 42,6%", font=fonte(30, True, mono=True), fill=(143, 240, 200))
    d.text((80, 240), "54 pb · ORF +1 · 4-48 · 45 nt", font=fonte(13, mono=True),
           fill=(143, 240, 200))
    # Lâmpada e botões.
    d.ellipse([386, 166, 406, 186], fill=(214, 60, 34), outline=(11, 41, 34), width=2)
    for cy, cor, rotulo in [(216, (63, 174, 98), "DEMO"), (264, (224, 168, 30), "DNA")]:
        d.ellipse([368, cy - 21, 410, cy + 21], fill=cor, outline=(11, 41, 34), width=3)
        d.text((389, cy), rotulo, font=fonte(11, True), fill=(16, 36, 30), anchor="mm")
    # Fenda de saída.
    d.rounded_rectangle([64, 276, 424, 292], radius=7, fill=(7, 27, 22))

    # ---- fita de papel saindo, descendo para a direita ----
    # A fita cresce com n_bases: comprimento proporcional ao impresso.
    linhas = [SEQ[i:i + 18] for i in range(0, len(SEQ), 18)]  # 3 linhas de 18
    impressas = 0
    altura_fita = 34 + 30 * ((n_bases + 17) // 18)
    x0, y0 = 84, 288
    x1, y1 = 84 + 18 * 21 + 24, y0 + altura_fita
    d.polygon([(x0, y0), (x1, y0), (x1 + 26, y1), (x0 + 26, y1)],
              fill=(253, 248, 231), outline=(203, 191, 158))
    for yy in range(y0 + 8, y1 - 4, 16):  # furos da margem
        d.ellipse([x0 + 7, yy, x0 + 13, yy + 6], fill=(220, 208, 172))
        d.ellipse([x1 + 12, yy, x1 + 18, yy + 6], fill=(220, 208, 172))
    d.text((x0 + 22, y0 + 8), "FITA · EXEMPLO_ALFA · FICTÍCIA",
           font=fonte(11, mono=True), fill=(122, 106, 66))
    for li, linha in enumerate(linhas):
        for ci, base in enumerate(linha):
            if impressas >= n_bases:
                break
            impressas += 1
            bx = x0 + 24 + ci * 21 + li * 5
            by = y0 + 30 + li * 30
            d.rounded_rectangle([bx, by, bx + 19, by + 24], radius=3, fill=FUNDOS[base])
            d.text((bx + 9.5, by + 12), base, font=fonte(15, True, mono=True),
                   fill=CORES[base], anchor="mm")

    # ---- cartão de resultados encostado na bancada (direita) ----
    d.rounded_rectangle([492, 52, 788, 340], radius=8, fill=(247, 243, 232),
                        outline=(203, 191, 158), width=2)
    d.text((516, 72), "leitura da fita", font=fonte(19, True), fill=(23, 63, 58))
    linhas_cartao = [
        ("comprimento", "54 pb"),
        ("composição", "A 14 · C 9 · G 14 · T 17"),
        ("conteúdo GC", "42,6% (23/54)"),
        ("ORF (6 quadros)", "+1 · 4-48 · 45 nt"),
        ("proteína", "MAKGSDREFGHIGK*"),
        ("alinhamento alfa×beta", "score 104 · 98,1% · 1 gap"),
    ]
    y = 104
    for rotulo, valor in linhas_cartao:
        d.text((516, y), rotulo, font=fonte(12), fill=(90, 107, 102))
        d.text((516, y + 15), valor, font=fonte(14, True, mono=True), fill=(23, 63, 58))
        y += 34
    d.text((516, 318), "sequências fictícias de demonstração",
           font=fonte(12), fill=(122, 106, 66))
    d.text((LARG // 2, ALT - 23), "100% local · 127.0.0.1:9190 · sem rede, sem nuvem",
           font=fonte(13), fill=(232, 220, 192), anchor="mm")
    return img


def main():
    assets = os.path.join(RAIZ, "assets")
    os.makedirs(assets, exist_ok=True)
    cena(len(SEQ)).save(os.path.join(assets, "print.png"))
    # GIF: a fita sai da máquina, 12 quadros imprimindo as bases.
    quadros = [cena(max(1, round(len(SEQ) * (i + 1) / 12))) for i in range(12)]
    quadros[0].save(os.path.join(assets, "demo.gif"), save_all=True,
                    append_images=quadros[1:], duration=220, loop=0)
    print("assets/print.png e assets/demo.gif gerados (820x460, 12 quadros)")


if __name__ == "__main__":
    main()
