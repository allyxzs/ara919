//! JSON mínimo, escrito à mão (sem crates): escapar, montar respostas
//! e ler campos string de um corpo JSON simples.

use crate::nucleo::{fmt1, Alinhamento, Analise};

pub fn escapar(s: &str) -> String {
    let mut saida = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '"' => saida.push_str("\\\""),
            '\\' => saida.push_str("\\\\"),
            '\n' => saida.push_str("\\n"),
            '\r' => saida.push_str("\\r"),
            '\t' => saida.push_str("\\t"),
            c if (c as u32) < 0x20 => saida.push_str(&format!("\\u{:04x}", c as u32)),
            c => saida.push(c),
        }
    }
    saida
}

fn texto(s: &str) -> String {
    format!("\"{}\"", escapar(s))
}

/// Número com 1 casa, ponto decimal (JSON não aceita vírgula).
fn numero1(v: f64) -> String {
    format!("{:.1}", v)
}

pub fn analise_json(a: &Analise) -> String {
    let c = &a.composicao;
    let orfs: Vec<String> = a
        .orfs
        .iter()
        .map(|o| {
            format!(
                "{{\"fita\":{},\"quadro\":{},\"inicio\":{},\"fim\":{},\"comprimento\":{},\"proteina\":{}}}",
                texto(&o.fita.to_string()),
                o.quadro,
                o.inicio,
                o.fim,
                o.comprimento,
                texto(&o.proteina)
            )
        })
        .collect();
    format!(
        "{{\"id\":{},\"descricao\":{},\"sequencia\":{},\"comprimento\":{},\
         \"composicao\":{{\"a\":{},\"c\":{},\"g\":{},\"t\":{},\"n\":{}}},\
         \"gc_pct\":{},\"gc_pct_texto\":{},\"orfs\":[{}],\"traducao_quadro1\":{}}}",
        texto(&a.id),
        texto(&a.descricao),
        texto(&a.sequencia),
        c.total(),
        c.a,
        c.c,
        c.g,
        c.t,
        c.n,
        numero1(a.gc_pct),
        texto(&format!("{}%", fmt1(a.gc_pct))),
        orfs.join(","),
        texto(&a.traducao_quadro1)
    )
}

pub fn alinhamento_json(al: &Alinhamento) -> String {
    format!(
        "{{\"a_alinhada\":{},\"b_alinhada\":{},\"marcadores\":{},\"score\":{},\
         \"identidades\":{},\"colunas\":{},\"gaps\":{},\"identidade_pct\":{},\
         \"identidade_pct_texto\":{}}}",
        texto(&al.a_alinhada),
        texto(&al.b_alinhada),
        texto(&al.marcadores),
        al.score,
        al.identidades,
        al.colunas,
        al.gaps,
        numero1(al.identidade_pct()),
        texto(&format!("{}%", fmt1(al.identidade_pct())))
    )
}

/// Lê um campo string de um JSON raso: {"sequencia":"ACGT..."}. Entende
/// os escapes comuns (\" \\ \/ \n \r \t \uXXXX). None se ausente/inválido.
pub fn campo_string(corpo: &str, campo: &str) -> Option<String> {
    let chave = format!("\"{}\"", campo);
    let pos = corpo.find(&chave)? + chave.len();
    let resto = corpo[pos..].trim_start();
    let resto = resto.strip_prefix(':')?.trim_start();
    let mut chars = resto.strip_prefix('"')?.chars();
    let mut saida = String::new();
    loop {
        match chars.next()? {
            '"' => return Some(saida),
            '\\' => match chars.next()? {
                '"' => saida.push('"'),
                '\\' => saida.push('\\'),
                '/' => saida.push('/'),
                'n' => saida.push('\n'),
                'r' => saida.push('\r'),
                't' => saida.push('\t'),
                'b' => saida.push('\u{0008}'),
                'f' => saida.push('\u{000c}'),
                'u' => {
                    let hex: String = chars.by_ref().take(4).collect();
                    let codigo = u32::from_str_radix(&hex, 16).ok()?;
                    saida.push(char::from_u32(codigo)?);
                }
                _ => return None,
            },
            c => saida.push(c),
        }
    }
}
