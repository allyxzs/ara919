//! Núcleo de biologia computacional clássica, só com a stdlib.
//!
//! Convenções:
//! - Bases aceitas: A, C, G, T, U (vira T) e N (base desconhecida).
//!   Espaços, dígitos de numeração e hífens de alinhamento são ignorados
//!   na limpeza; qualquer outra letra é erro explícito.
//! - GC% = (G+C) / (A+C+G+T) × 100 — N fica fora do denominador.
//! - ORF = ATG até o primeiro códon de parada no mesmo quadro, inclusive,
//!   nos 3 quadros da fita direta e nos 3 da reversa complementar.
//! - Tradução pela tabela de códons padrão (NCBI transl_table=1);
//!   códon com N vira `X`; códon incompleto no fim é descartado.
//! - Alinhamento global Needleman–Wunsch: match +2, mismatch −1, gap −2
//!   (penalidade linear). Desempate no traceback: diagonal, cima, esquerda.

/// Um registro FASTA: identificador, descrição e sequência limpa.
#[derive(Debug, Clone, PartialEq)]
pub struct Registro {
    pub id: String,
    pub descricao: String,
    pub sequencia: String,
}

/// Contagem de bases de uma sequência.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Composicao {
    pub a: usize,
    pub c: usize,
    pub g: usize,
    pub t: usize,
    pub n: usize,
}

impl Composicao {
    pub fn total(&self) -> usize {
        self.a + self.c + self.g + self.t + self.n
    }
    /// Bases que entram no denominador do GC (tudo menos N).
    pub fn definidas(&self) -> usize {
        self.a + self.c + self.g + self.t
    }
}

/// Um quadro aberto de leitura (ORF) encontrado.
#[derive(Debug, Clone, PartialEq)]
pub struct Orf {
    /// '+' fita direta, '−' reversa complementar (guardado como '-').
    pub fita: char,
    /// Quadro de leitura 1..=3 dentro da fita.
    pub quadro: usize,
    /// Início 1-based na sequência original (sempre <= fim).
    pub inicio: usize,
    /// Fim 1-based na sequência original, incluindo o códon de parada.
    pub fim: usize,
    /// Comprimento em nucleotídeos, incluindo ATG e parada.
    pub comprimento: usize,
    /// Proteína traduzida, terminando em '*'.
    pub proteina: String,
}

/// Resultado de um alinhamento global.
#[derive(Debug, Clone, PartialEq)]
pub struct Alinhamento {
    pub a_alinhada: String,
    pub b_alinhada: String,
    /// Linha do meio: '|' identidade, ':' mismatch, ' ' gap.
    pub marcadores: String,
    pub score: i32,
    pub identidades: usize,
    pub gaps: usize,
    /// Comprimento do alinhamento (colunas).
    pub colunas: usize,
}

impl Alinhamento {
    pub fn identidade_pct(&self) -> f64 {
        if self.colunas == 0 {
            0.0
        } else {
            self.identidades as f64 * 100.0 / self.colunas as f64
        }
    }
}

/// Análise completa de um registro.
#[derive(Debug, Clone, PartialEq)]
pub struct Analise {
    pub id: String,
    pub descricao: String,
    pub sequencia: String,
    pub composicao: Composicao,
    pub gc_pct: f64,
    pub orfs: Vec<Orf>,
    /// Tradução do quadro +1 da sequência inteira.
    pub traducao_quadro1: String,
}

/// Limpa e valida uma sequência solta (sem cabeçalho FASTA).
/// Maiúsculas, U→T; remove espaços, quebras, dígitos e '-'.
pub fn limpar_sequencia(bruta: &str) -> Result<String, String> {
    let mut saida = String::new();
    for ch in bruta.chars() {
        match ch {
            ' ' | '\t' | '\n' | '\r' | '-' | '0'..='9' => {}
            'A' | 'a' => saida.push('A'),
            'C' | 'c' => saida.push('C'),
            'G' | 'g' => saida.push('G'),
            'T' | 't' | 'U' | 'u' => saida.push('T'),
            'N' | 'n' => saida.push('N'),
            outro => {
                return Err(format!(
                    "caractere inválido na sequência: '{}' (aceito: A, C, G, T, U, N)",
                    outro
                ))
            }
        }
    }
    if saida.is_empty() {
        return Err("sequência vazia".to_string());
    }
    Ok(saida)
}

/// Parser FASTA: registros começam com '>'; linhas ';' são comentário.
/// Sequência antes do primeiro cabeçalho é erro. Linhas em branco ok.
pub fn parse_fasta(texto: &str) -> Result<Vec<Registro>, String> {
    let mut registros: Vec<Registro> = Vec::new();
    let mut atual: Option<(String, String, String)> = None;
    for (n, linha_bruta) in texto.lines().enumerate() {
        let linha = linha_bruta.trim();
        if linha.is_empty() || linha.starts_with(';') {
            continue;
        }
        if let Some(cabecalho) = linha.strip_prefix('>') {
            if let Some((id, desc, seq)) = atual.take() {
                registros.push(fechar_registro(id, desc, &seq)?);
            }
            let cabecalho = cabecalho.trim();
            if cabecalho.is_empty() {
                return Err(format!("linha {}: cabeçalho FASTA vazio após '>'", n + 1));
            }
            let (id, desc) = match cabecalho.split_once(char::is_whitespace) {
                Some((i, d)) => (i.to_string(), d.trim().to_string()),
                None => (cabecalho.to_string(), String::new()),
            };
            atual = Some((id, desc, String::new()));
        } else {
            match &mut atual {
                Some((_, _, seq)) => seq.push_str(linha),
                None => {
                    return Err(format!(
                        "linha {}: sequência antes do primeiro cabeçalho '>'",
                        n + 1
                    ))
                }
            }
        }
    }
    if let Some((id, desc, seq)) = atual.take() {
        registros.push(fechar_registro(id, desc, &seq)?);
    }
    if registros.is_empty() {
        return Err("nenhum registro FASTA encontrado (esperado cabeçalho '>')".to_string());
    }
    Ok(registros)
}

fn fechar_registro(id: String, descricao: String, seq_bruta: &str) -> Result<Registro, String> {
    let sequencia = limpar_sequencia(seq_bruta)
        .map_err(|e| format!("registro '{}': {}", id, e))?;
    Ok(Registro { id, descricao, sequencia })
}

pub fn composicao(seq: &str) -> Composicao {
    let mut c = Composicao::default();
    for b in seq.bytes() {
        match b {
            b'A' => c.a += 1,
            b'C' => c.c += 1,
            b'G' => c.g += 1,
            b'T' => c.t += 1,
            _ => c.n += 1,
        }
    }
    c
}

/// Conteúdo GC em porcentagem (0..=100). Sem bases definidas, 0.
pub fn conteudo_gc(seq: &str) -> f64 {
    let c = composicao(seq);
    if c.definidas() == 0 {
        0.0
    } else {
        (c.g + c.c) as f64 * 100.0 / c.definidas() as f64
    }
}

/// GC% em janelas deslizantes (para o gráfico): (início 1-based, gc%).
pub fn gc_janelas(seq: &str, janela: usize, passo: usize) -> Vec<(usize, f64)> {
    let bytes = seq.as_bytes();
    if bytes.is_empty() || janela == 0 || passo == 0 {
        return Vec::new();
    }
    let mut pontos = Vec::new();
    let mut inicio = 0usize;
    loop {
        let fim = (inicio + janela).min(bytes.len());
        let trecho = &seq[inicio..fim];
        pontos.push((inicio + 1, conteudo_gc(trecho)));
        if fim == bytes.len() {
            break;
        }
        inicio += passo;
    }
    pontos
}

/// Reversa complementar (A↔T, C↔G, N→N), lida de trás para frente.
pub fn reversa_complementar(seq: &str) -> String {
    seq.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'T' => 'A',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'N',
        })
        .collect()
}

/// Tabela de códons padrão: índice = b1*16 + b2*4 + b3, com T=0,C=1,A=2,G=3
/// (a ordem clássica T,C,A,G). '*' = parada.
const CODONS: &[u8; 64] =
    b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

fn indice_base(b: u8) -> Option<usize> {
    match b {
        b'T' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    }
}

/// Traduz um códon (3 bases). N ou base estranha → 'X'.
pub fn traduzir_codon(codon: &[u8]) -> char {
    if codon.len() != 3 {
        return 'X';
    }
    match (indice_base(codon[0]), indice_base(codon[1]), indice_base(codon[2])) {
        (Some(a), Some(b), Some(c)) => CODONS[a * 16 + b * 4 + c] as char,
        _ => 'X',
    }
}

/// Traduz a sequência a partir do deslocamento `quadro` (0, 1 ou 2).
/// Códon final incompleto é descartado; parada vira '*' e a tradução
/// continua (quem para no '*' é a busca de ORFs, não o tradutor).
pub fn traduzir(seq: &str, quadro: usize) -> String {
    let bytes = seq.as_bytes();
    let mut proteina = String::new();
    let mut i = quadro;
    while i + 3 <= bytes.len() {
        proteina.push(traduzir_codon(&bytes[i..i + 3]));
        i += 3;
    }
    proteina
}

fn eh_parada(codon: &[u8]) -> bool {
    codon == b"TAA" || codon == b"TAG" || codon == b"TGA"
}

/// Busca ORFs nos 6 quadros: ATG até a primeira parada no quadro,
/// comprimento mínimo `min_nt` (incluindo ATG e parada). Depois de uma
/// ORF, a varredura daquele quadro salta para depois da parada, então
/// ATGs aninhados dentro de uma ORF já reportada não duplicam o achado.
/// Resultado ordenado por fita ('+' antes), início e quadro.
pub fn buscar_orfs(seq: &str, min_nt: usize) -> Vec<Orf> {
    let mut orfs = Vec::new();
    let reversa = reversa_complementar(seq);
    for (fita, texto) in [('+', seq), ('-', reversa.as_str())] {
        let bytes = texto.as_bytes();
        for quadro in 0..3usize {
            let mut i = quadro;
            while i + 3 <= bytes.len() {
                if &bytes[i..i + 3] == b"ATG" {
                    let mut j = i;
                    while j + 3 <= bytes.len() && !eh_parada(&bytes[j..j + 3]) {
                        j += 3;
                    }
                    if j + 3 <= bytes.len() {
                        let comprimento = j + 3 - i;
                        if comprimento >= min_nt {
                            // Coordenadas 1-based na sequência original.
                            let (inicio, fim) = if fita == '+' {
                                (i + 1, j + 3)
                            } else {
                                (seq.len() - (j + 3) + 1, seq.len() - i)
                            };
                            orfs.push(Orf {
                                fita,
                                quadro: quadro + 1,
                                inicio,
                                fim,
                                comprimento,
                                proteina: traduzir(&texto[i..j + 3], 0),
                            });
                        }
                        i = j + 3;
                        continue;
                    }
                }
                i += 3;
            }
        }
    }
    orfs.sort_by(|x, y| {
        (x.fita != '+', x.inicio, x.quadro).cmp(&(y.fita != '+', y.inicio, y.quadro))
    });
    orfs
}

/// Alinhamento global Needleman–Wunsch (match +2, mismatch −1, gap −2).
/// Pensado para sequências pequenas: recusa produto acima de 4 milhões
/// de células para não estourar a memória com genomas inteiros.
pub fn alinhar(a: &str, b: &str) -> Result<Alinhamento, String> {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    if a.is_empty() || b.is_empty() {
        return Err("alinhamento pede duas sequências não vazias".to_string());
    }
    if (a.len() + 1) * (b.len() + 1) > 4_000_001 {
        return Err(format!(
            "sequências grandes demais para o alinhamento de bancada ({} × {} pb; teto ≈ 2000 × 2000)",
            a.len(),
            b.len()
        ));
    }
    const MATCH: i32 = 2;
    const MISMATCH: i32 = -1;
    const GAP: i32 = -2;
    let (na, nb) = (a.len(), b.len());
    let largura = nb + 1;
    let mut dp = vec![0i32; (na + 1) * largura];
    for i in 1..=na {
        dp[i * largura] = GAP * i as i32;
    }
    for j in 1..=nb {
        dp[j] = GAP * j as i32;
    }
    for i in 1..=na {
        for j in 1..=nb {
            let diag = dp[(i - 1) * largura + (j - 1)]
                + if a[i - 1] == b[j - 1] { MATCH } else { MISMATCH };
            let cima = dp[(i - 1) * largura + j] + GAP;
            let esquerda = dp[i * largura + (j - 1)] + GAP;
            dp[i * largura + j] = diag.max(cima).max(esquerda);
        }
    }
    // Traceback determinístico: diagonal, depois cima, depois esquerda.
    let (mut i, mut j) = (na, nb);
    let (mut aa, mut bb) = (Vec::new(), Vec::new());
    while i > 0 || j > 0 {
        let atual = dp[i * largura + j];
        if i > 0
            && j > 0
            && atual
                == dp[(i - 1) * largura + (j - 1)]
                    + if a[i - 1] == b[j - 1] { MATCH } else { MISMATCH }
        {
            aa.push(a[i - 1]);
            bb.push(b[j - 1]);
            i -= 1;
            j -= 1;
        } else if i > 0 && atual == dp[(i - 1) * largura + j] + GAP {
            aa.push(a[i - 1]);
            bb.push(b'-');
            i -= 1;
        } else {
            aa.push(b'-');
            bb.push(b[j - 1]);
            j -= 1;
        }
    }
    aa.reverse();
    bb.reverse();
    let a_alinhada = String::from_utf8(aa).expect("bases ASCII");
    let b_alinhada = String::from_utf8(bb).expect("bases ASCII");
    let mut marcadores = String::new();
    let (mut identidades, mut gaps) = (0usize, 0usize);
    for (x, y) in a_alinhada.bytes().zip(b_alinhada.bytes()) {
        if x == b'-' || y == b'-' {
            marcadores.push(' ');
            gaps += 1;
        } else if x == y {
            marcadores.push('|');
            identidades += 1;
        } else {
            marcadores.push(':');
        }
    }
    Ok(Alinhamento {
        colunas: a_alinhada.len(),
        score: dp[na * largura + nb],
        a_alinhada,
        b_alinhada,
        marcadores,
        identidades,
        gaps,
    })
}

/// Análise completa de um registro (composição, GC, ORFs, tradução +1).
pub fn analisar(registro: &Registro, min_orf_nt: usize) -> Analise {
    Analise {
        id: registro.id.clone(),
        descricao: registro.descricao.clone(),
        sequencia: registro.sequencia.clone(),
        composicao: composicao(&registro.sequencia),
        gc_pct: conteudo_gc(&registro.sequencia),
        orfs: buscar_orfs(&registro.sequencia, min_orf_nt),
        traducao_quadro1: traduzir(&registro.sequencia, 0),
    }
}

/// Formata com 1 casa e vírgula decimal (pt-BR): 42.592… → "42,6".
pub fn fmt1(v: f64) -> String {
    format!("{:.1}", v).replace('.', ",")
}

/// Relatório de texto de uma análise (usado na CLI e na demo).
pub fn relatorio(a: &Analise, min_orf_nt: usize) -> String {
    let c = &a.composicao;
    let mut s = String::new();
    s.push_str(&format!("> {} — {}\n", a.id, a.descricao));
    s.push_str(&format!(
        "  comprimento: {} pb · A {} · C {} · G {} · T {} · N {}\n",
        c.total(), c.a, c.c, c.g, c.t, c.n
    ));
    s.push_str(&format!(
        "  conteúdo GC: {}% ({}/{} bases definidas)\n",
        fmt1(a.gc_pct),
        c.g + c.c,
        c.definidas()
    ));
    s.push_str(&format!(
        "  ORFs (6 quadros, mínimo {} nt): {}\n",
        min_orf_nt,
        a.orfs.len()
    ));
    for o in &a.orfs {
        s.push_str(&format!(
            "    fita {} quadro {} · {}–{} · {} nt · {}\n",
            o.fita, o.quadro, o.inicio, o.fim, o.comprimento, o.proteina
        ));
    }
    s.push_str(&format!("  tradução quadro +1: {}\n", a.traducao_quadro1));
    s
}

/// Relatório de texto de um alinhamento, em blocos de 60 colunas.
pub fn relatorio_alinhamento(al: &Alinhamento) -> String {
    let mut s = format!(
        "  score {} · identidades {}/{} ({}%) · gaps {}\n",
        al.score,
        al.identidades,
        al.colunas,
        fmt1(al.identidade_pct()),
        al.gaps
    );
    let (a, m, b) = (al.a_alinhada.as_bytes(), al.marcadores.as_bytes(), al.b_alinhada.as_bytes());
    let mut i = 0;
    while i < a.len() {
        let fim = (i + 60).min(a.len());
        s.push_str(&format!("  {}\n", String::from_utf8_lossy(&a[i..fim])));
        s.push_str(&format!("  {}\n", String::from_utf8_lossy(&m[i..fim])));
        s.push_str(&format!("  {}\n", String::from_utf8_lossy(&b[i..fim])));
        i = fim;
    }
    s
}
