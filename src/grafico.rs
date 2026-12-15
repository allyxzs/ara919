//! `assets/grafico.svg` gerado pelo próprio código (comando `grafico`),
//! determinístico byte a byte: composição de bases, GC% em janelas
//! deslizantes e o mapa da ORF da sequência fictícia `exemplo_alfa`.

use crate::exemplo::analises_demo;
use crate::nucleo::{fmt1, gc_janelas};

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

pub fn grafico_svg() -> String {
    let analises = analises_demo();
    let a = &analises[0];
    let c = &a.composicao;
    let bases = [
        ("A", c.a, "#2e9e5b"),
        ("C", c.c, "#2b6cb0"),
        ("G", c.g, "#d69a1f"),
        ("T", c.t, "#c0392b"),
    ];
    let maximo = bases.iter().map(|b| b.1).max().unwrap_or(1) as f64;

    let mut s = String::new();
    s.push_str("<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"820\" height=\"460\" viewBox=\"0 0 820 460\">\n");
    s.push_str("<rect width=\"820\" height=\"460\" fill=\"#f7f3e8\"/>\n");
    s.push_str("<text x=\"40\" y=\"44\" font-family=\"monospace\" font-size=\"21\" fill=\"#173f3a\">ARA 919 · Biologia Computacional</text>\n");
    s.push_str(&format!(
        "<text x=\"40\" y=\"68\" font-family=\"monospace\" font-size=\"13\" fill=\"#5a6b66\">{} (sequência fictícia) · {} pb · GC {}%</text>\n",
        esc(&a.id),
        c.total(),
        fmt1(a.gc_pct)
    ));

    // Barras de composição (esquerda).
    s.push_str("<text x=\"40\" y=\"104\" font-family=\"monospace\" font-size=\"13\" fill=\"#173f3a\">composição de bases</text>\n");
    for (i, (letra, qtd, cor)) in bases.iter().enumerate() {
        let x = 56.0 + i as f64 * 72.0;
        let altura = *qtd as f64 / maximo * 150.0;
        let y = 290.0 - altura;
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"44\" height=\"{:.1}\" fill=\"{}\"/>\n",
            x, y, altura, cor
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-family=\"monospace\" font-size=\"13\" text-anchor=\"middle\" fill=\"#173f3a\">{}</text>\n",
            x + 22.0,
            y - 8.0,
            qtd
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"312\" font-family=\"monospace\" font-size=\"15\" text-anchor=\"middle\" fill=\"#173f3a\">{}</text>\n",
            x + 22.0,
            letra
        ));
    }
    s.push_str("<line x1=\"40\" y1=\"290\" x2=\"356\" y2=\"290\" stroke=\"#173f3a\" stroke-width=\"2\"/>\n");

    // GC% em janelas de 9 pb, passo 3 (direita).
    let pontos = gc_janelas(&a.sequencia, 9, 3);
    s.push_str("<text x=\"410\" y=\"104\" font-family=\"monospace\" font-size=\"13\" fill=\"#173f3a\">GC% em janelas de 9 pb (passo 3)</text>\n");
    s.push_str("<rect x=\"410\" y=\"120\" width=\"370\" height=\"170\" fill=\"#fffdf4\" stroke=\"#cbbf9e\"/>\n");
    // Linha dos 50%.
    s.push_str("<line x1=\"410\" y1=\"205\" x2=\"780\" y2=\"205\" stroke=\"#cbbf9e\" stroke-dasharray=\"5 4\"/>\n");
    s.push_str("<text x=\"416\" y=\"200\" font-family=\"monospace\" font-size=\"10\" fill=\"#5a6b66\">50%</text>\n");
    let n = pontos.len().max(2) as f64;
    let coords: Vec<String> = pontos
        .iter()
        .enumerate()
        .map(|(i, (_, gc))| {
            let x = 424.0 + i as f64 * (342.0 / (n - 1.0));
            let y = 290.0 - gc / 100.0 * 170.0;
            format!("{:.1},{:.1}", x, y)
        })
        .collect();
    s.push_str(&format!(
        "<polyline points=\"{}\" fill=\"none\" stroke=\"#177e70\" stroke-width=\"3\"/>\n",
        coords.join(" ")
    ));
    for (i, (_, gc)) in pontos.iter().enumerate() {
        let x = 424.0 + i as f64 * (342.0 / (n - 1.0));
        let y = 290.0 - gc / 100.0 * 170.0;
        s.push_str(&format!(
            "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"3.5\" fill=\"#173f3a\"/>\n",
            x, y
        ));
    }

    // Mapa da ORF sobre a fita (rodapé): trilho 1..54, ORF 4–48 destacada.
    s.push_str("<text x=\"40\" y=\"352\" font-family=\"monospace\" font-size=\"13\" fill=\"#173f3a\">mapa da fita e da ORF (quadro +1)</text>\n");
    let (x0, x1) = (40.0f64, 780.0f64);
    let total = c.total() as f64;
    s.push_str(&format!(
        "<rect x=\"{:.1}\" y=\"368\" width=\"{:.1}\" height=\"26\" fill=\"#e9e0c8\" stroke=\"#cbbf9e\"/>\n",
        x0,
        x1 - x0
    ));
    for o in &a.orfs {
        let ox = x0 + (o.inicio - 1) as f64 / total * (x1 - x0);
        let ow = o.comprimento as f64 / total * (x1 - x0);
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"368\" width=\"{:.1}\" height=\"26\" fill=\"#177e70\"/>\n",
            ox, ow
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"386\" font-family=\"monospace\" font-size=\"12\" text-anchor=\"middle\" fill=\"#ffffff\">ORF {}–{} · {} nt · {}</text>\n",
            ox + ow / 2.0,
            o.inicio,
            o.fim,
            o.comprimento,
            esc(&o.proteina)
        ));
    }
    s.push_str("<text x=\"40\" y=\"416\" font-family=\"monospace\" font-size=\"11\" fill=\"#5a6b66\">1</text>\n");
    s.push_str(&format!(
        "<text x=\"780\" y=\"416\" font-family=\"monospace\" font-size=\"11\" text-anchor=\"end\" fill=\"#5a6b66\">{}</text>\n",
        c.total()
    ));
    s.push_str("<text x=\"40\" y=\"442\" font-family=\"monospace\" font-size=\"11\" fill=\"#5a6b66\">gerado pelo próprio ara919 (comando grafico) · dados fictícios de demonstração · 100% local</text>\n");
    s.push_str("</svg>\n");
    s
}
