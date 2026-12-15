//! Testes de integração do ARA 919: núcleo, demo, CLI e servidor.

use std::process::Command;

use ara919::exemplo::{alinhamento_demo, analises_demo, FASTA_DEMO, MIN_ORF_DEMO};
use ara919::grafico::grafico_svg;
use ara919::nucleo::{
    alinhar, analisar, buscar_orfs, composicao, conteudo_gc, gc_janelas, limpar_sequencia,
    parse_fasta, reversa_complementar, traduzir,
};
use ara919::web::rotear;

#[test]
fn fasta_parseia_registros_e_descricoes() {
    let r = parse_fasta(">alfa primeira descricao\nACGT\nacgt\n>beta\nTTTT\n").unwrap();
    assert_eq!(r.len(), 2);
    assert_eq!(r[0].id, "alfa");
    assert_eq!(r[0].descricao, "primeira descricao");
    assert_eq!(r[0].sequencia, "ACGTACGT");
    assert_eq!(r[1].sequencia, "TTTT");
}

#[test]
fn fasta_rejeita_erros_claros() {
    assert!(parse_fasta("ACGT\n").is_err(), "sequência sem cabeçalho");
    assert!(parse_fasta(">\nACGT\n").is_err(), "cabeçalho vazio");
    assert!(parse_fasta(">x\nACGX\n").is_err(), "base inválida");
    assert!(parse_fasta("").is_err(), "vazio");
    assert!(parse_fasta(">x\n\n").is_err(), "registro sem sequência");
}

#[test]
fn limpeza_aceita_u_n_espacos_e_recusa_lixo() {
    assert_eq!(limpar_sequencia("ac gu\n10 nt").unwrap(), "ACGTNT");
    assert!(limpar_sequencia("ACGZ").is_err());
    assert!(limpar_sequencia("   ").is_err());
}

#[test]
fn gc_e_composicao_da_demo() {
    let analises = analises_demo();
    let alfa = &analises[0];
    assert_eq!(alfa.composicao.total(), 54);
    assert_eq!(
        (alfa.composicao.a, alfa.composicao.c, alfa.composicao.g, alfa.composicao.t),
        (14, 9, 14, 17)
    );
    assert!((alfa.gc_pct - 42.5926).abs() < 0.001, "GC {}", alfa.gc_pct);
    let beta = &analises[1];
    assert_eq!(beta.composicao.total(), 53);
    assert!((beta.gc_pct - 41.5094).abs() < 0.001, "GC {}", beta.gc_pct);
    // N fora do denominador.
    assert_eq!(conteudo_gc("GCNN"), 100.0);
    assert_eq!(composicao("ACGTN").n, 1);
}

#[test]
fn gc_janelas_desliza() {
    let pontos = gc_janelas("GGGAAACCC", 3, 3);
    assert_eq!(pontos, vec![(1, 100.0), (4, 0.0), (7, 100.0)]);
}

#[test]
fn reversa_complementar_confere() {
    assert_eq!(reversa_complementar("AAACGTN"), "NACGTTT");
    let s = "TTTATGGCTAAAGGTTCT";
    assert_eq!(reversa_complementar(&reversa_complementar(s)), s);
}

#[test]
fn traducao_tabela_padrao() {
    assert_eq!(traduzir("ATGGCTAAATAA", 0), "MAK*");
    assert_eq!(traduzir("TTTGGCCAT", 0), "FGH");
    assert_eq!(traduzir("ATGTGG", 0), "MW", "TGG é o único códon de W");
    assert_eq!(traduzir("ATGNNNTAA", 0), "MX*", "códon com N vira X");
    assert_eq!(traduzir("ATGGC", 0), "M", "códon incompleto descartado");
    assert_eq!(traduzir("AATGGCT", 1), "MA", "quadro +2");
}

#[test]
fn orf_da_demo_no_quadro_mais_um() {
    let alfa = &analises_demo()[0];
    assert_eq!(alfa.orfs.len(), 1);
    let orf = &alfa.orfs[0];
    assert_eq!(orf.fita, '+');
    assert_eq!(orf.quadro, 1);
    assert_eq!((orf.inicio, orf.fim, orf.comprimento), (4, 48, 45));
    assert_eq!(orf.proteina, "MAKGSDREFGHIGK*");
    assert_eq!(alfa.traducao_quadro1, "FMAKGSDREFGHIGK*GP");
}

#[test]
fn orf_na_fita_reversa_mapeia_coordenadas() {
    // Reversa complementar de ATG AAA TAA embutida entre flancos.
    let seq = format!("GGG{}CCC", reversa_complementar("ATGAAATAA"));
    let orfs = buscar_orfs(&seq, 9);
    assert_eq!(orfs.len(), 1, "{:?}", orfs);
    assert_eq!(orfs[0].fita, '-');
    assert_eq!((orfs[0].inicio, orfs[0].fim), (4, 12));
    assert_eq!(orfs[0].proteina, "MK*");
    // Comprimento mínimo filtra.
    assert!(buscar_orfs(&seq, 30).is_empty());
}

#[test]
fn alinhamento_da_demo() {
    let al = alinhamento_demo();
    assert_eq!(al.score, 104);
    assert_eq!((al.identidades, al.colunas, al.gaps), (53, 54, 1));
    assert!((al.identidade_pct() - 98.148).abs() < 0.001);
    assert!(al.a_alinhada.contains('-') || al.b_alinhada.contains('-'));
    assert_eq!(al.marcadores.matches('|').count(), 53);
}

#[test]
fn alinhamento_casos_base() {
    let igual = alinhar("ACGT", "ACGT").unwrap();
    assert_eq!((igual.score, igual.identidades, igual.gaps), (8, 4, 0));
    let troca = alinhar("ACGT", "ACCT").unwrap();
    assert_eq!(troca.score, 2 + 2 - 1 + 2);
    assert_eq!(troca.marcadores, "||:|");
    let gap = alinhar("ACGT", "AGT").unwrap();
    assert_eq!(gap.score, 2 - 2 + 2 + 2);
    assert_eq!(gap.gaps, 1);
    assert!(alinhar("", "ACGT").is_err());
}

#[test]
fn exemplo_em_disco_bate_com_a_demo() {
    let caminho = concat!(env!("CARGO_MANIFEST_DIR"), "/exemplo/exemplo.fasta");
    let texto = std::fs::read_to_string(caminho).unwrap();
    assert_eq!(texto, FASTA_DEMO);
    let registros = parse_fasta(&texto).unwrap();
    let a = analisar(&registros[0], MIN_ORF_DEMO);
    assert_eq!(a.orfs[0].proteina, "MAKGSDREFGHIGK*");
}

#[test]
fn grafico_e_deterministico_e_tem_os_valores() {
    let g1 = grafico_svg();
    assert_eq!(g1, grafico_svg());
    assert!(g1.contains("GC 42,6%"));
    assert!(g1.contains("ORF 4–48 · 45 nt · MAKGSDREFGHIGK*"));
    assert!(g1.starts_with("<svg"));
}

#[test]
fn servidor_health_demo_e_rotas_do_dominio() {
    let (status, _, corpo) = rotear("GET", "/api/health", "");
    assert_eq!(status, "200 OK");
    assert!(corpo.contains("\"agente\":\"ara919\""));
    assert!(corpo.contains("\"porta\":9190"));

    let (status, _, corpo) = rotear("GET", "/api/demo", "");
    assert_eq!(status, "200 OK");
    assert!(corpo.contains("\"gc_pct\":42.6"), "{}", corpo);
    assert!(corpo.contains("MAKGSDREFGHIGK*"));
    assert!(corpo.contains("\"score\":104"));

    let (status, _, corpo) = rotear(
        "POST",
        "/api/analisar",
        "{\"sequencia\":\"TTTATGGCTAAAGGTTCTGATCGTGAATTTGGCCATATCGGTAAATAAGGGCCC\"}",
    );
    assert_eq!(status, "200 OK");
    assert!(corpo.contains("\"comprimento\":54"));
    assert!(corpo.contains("\"traducao_quadro1\":\"FMAKGSDREFGHIGK*GP\""));

    let (status, _, corpo) = rotear(
        "POST",
        "/api/analisar",
        "{\"fasta\":\">x teste\\nATGGCTAAATAA\"}",
    );
    assert_eq!(status, "200 OK");
    assert!(corpo.contains("\"id\":\"x\""));

    let (status, _, corpo) = rotear("POST", "/api/alinhar", "{\"a\":\"ACGT\",\"b\":\"AGT\"}");
    assert_eq!(status, "200 OK");
    assert!(corpo.contains("\"gaps\":1"));

    let (status, _, _) = rotear("POST", "/api/analisar", "{\"sequencia\":\"ACGZ\"}");
    assert_eq!(status, "400 Bad Request");
    let (status, _, _) = rotear("GET", "/nada", "");
    assert_eq!(status, "404 Not Found");
}

#[test]
fn pagina_mostra_o_analisador_e_dados_da_demo() {
    let (status, tipo, corpo) = rotear("GET", "/", "");
    assert_eq!(status, "200 OK");
    assert!(tipo.starts_with("text/html"));
    assert!(corpo.contains("fita de sequenciamento"));
    assert!(corpo.contains("GC 42,6%"));
    assert!(corpo.contains("MAKGSDREFGHIGK*"));
    assert!(corpo.contains("FICTÍCIA"));
    assert!(!corpo.contains("http://cdn") && !corpo.contains("https://cdn"));
}

fn rodar_cli(args: &[&str]) -> (bool, String) {
    let saida = Command::new(env!("CARGO_BIN_EXE_ara919"))
        .args(args)
        .output()
        .expect("binário da CLI roda");
    (
        saida.status.success(),
        String::from_utf8_lossy(&saida.stdout).to_string(),
    )
}

#[test]
fn cli_demo_traduzir_alinhar_e_versao() {
    let (ok, demo) = rodar_cli(&["demo"]);
    assert!(ok);
    assert!(demo.contains("conteúdo GC: 42,6% (23/54"), "{}", demo);
    assert!(demo.contains("fita + quadro 1 · 4–48 · 45 nt · MAKGSDREFGHIGK*"));
    assert!(demo.contains("score 104 · identidades 53/54 (98,1%) · gaps 1"));

    let (ok, traducao) = rodar_cli(&["traduzir", "ATGGCTAAATAA"]);
    assert!(ok);
    assert!(traducao.contains("MAK*"));

    let (ok, alinhamento) = rodar_cli(&["alinhar", "ACGT", "AGT"]);
    assert!(ok);
    assert!(alinhamento.contains("gaps 1"));

    let (ok, versao) = rodar_cli(&["--version"]);
    assert!(ok);
    assert_eq!(versao.trim(), "ara919 1.0.0");

    let (ok, ajuda) = rodar_cli(&["--help"]);
    assert!(ok);
    assert!(ajuda.contains("127.0.0.1:9190"));
}

#[test]
fn cli_analisar_arquivo_de_exemplo() {
    let caminho = concat!(env!("CARGO_MANIFEST_DIR"), "/exemplo/exemplo.fasta");
    let (ok, saida) = rodar_cli(&["analisar", caminho]);
    assert!(ok, "{}", saida);
    assert!(saida.contains("exemplo_alfa"));
    assert!(saida.contains("exemplo_beta"));
    assert!(saida.contains("conteúdo GC: 41,5% (22/53"));
}
