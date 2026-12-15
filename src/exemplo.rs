//! Sequências de demonstração: FICTÍCIAS, inventadas para a bancada.
//! O mesmo texto vive em `exemplo/exemplo.fasta` (teste confere os dois).
//!
//! - `exemplo_alfa`: 54 pb, GC 42,6% (23/54), uma ORF no quadro +1
//!   (4–48, 45 nt) que traduz para MAKGSDREFGHIGK*.
//! - `exemplo_beta`: a mesma fita com uma deleção de 1 base (53 pb).
//! - Alinhar alfa × beta: score 104, 53/54 identidades (98,1%), 1 gap.

use crate::nucleo::{alinhar, analisar, parse_fasta, Alinhamento, Analise, Registro};

pub const FASTA_DEMO: &str = "\
>exemplo_alfa sequencia ficticia de demonstracao (nao e um gene real)
TTTATGGCTAAAGGTTCTGATCGTGAATTTGGCCATATCGGTAAATAAGGGCCC
>exemplo_beta variante ficticia com uma delecao de 1 base
TTTATGGCTAAAGGTTCTGATCGTGAATTTGCCATATCGGTAAATAAGGGCCC
";

/// Comprimento mínimo de ORF usado na demo e como padrão da CLI.
pub const MIN_ORF_DEMO: usize = 30;

pub fn registros_demo() -> Vec<Registro> {
    parse_fasta(FASTA_DEMO).expect("FASTA de demonstração é válido")
}

pub fn analises_demo() -> Vec<Analise> {
    registros_demo()
        .iter()
        .map(|r| analisar(r, MIN_ORF_DEMO))
        .collect()
}

pub fn alinhamento_demo() -> Alinhamento {
    let r = registros_demo();
    alinhar(&r[0].sequencia, &r[1].sequencia).expect("alinhamento da demo é válido")
}
