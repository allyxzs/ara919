//! CLI do ARA 919 · Biologia Computacional:
//! demo, analisar, traduzir, alinhar, grafico, serve, --version/--help.

use std::process::ExitCode;

use ara919::exemplo::{alinhamento_demo, analises_demo, MIN_ORF_DEMO};
use ara919::grafico::grafico_svg;
use ara919::nucleo::{
    alinhar, analisar, limpar_sequencia, parse_fasta, relatorio, relatorio_alinhamento,
    reversa_complementar, traduzir, Registro,
};
use ara919::web::{servir, PORTA_PADRAO};

const VERSAO: &str = "ara919 1.0.0";

const AJUDA: &str = "\
ARA 919 · Biologia Computacional — genomas, proteínas e vida em dados
Analisador de bancada 100% local: FASTA, conteúdo GC, ORFs nos 6 quadros,
tradução pela tabela de códons padrão e alinhamento Needleman–Wunsch.

Uso:
  ara919 demo                       sequências fictícias de demonstração
  ara919 analisar arquivo.fasta     GC, composição, ORFs e tradução de cada registro
  ara919 traduzir SEQUENCIA         traduz no quadro +1 (ou --quadro 2/3, --reversa)
  ara919 alinhar SEQ1 SEQ2          alinhamento global (sequências ou arquivos .fasta)
  ara919 grafico [caminho]          gera o SVG (padrão: assets/grafico.svg)
  ara919 serve [porta]              analisador em http://127.0.0.1:9190/
  ara919 --version                  versão
  ara919 --help                     esta ajuda

Opções:
  analisar --min-orf N    comprimento mínimo da ORF em nt (padrão 30)
  traduzir --arquivo F    traduz o primeiro registro de um FASTA
  traduzir --quadro N     quadro de leitura 1, 2 ou 3 (padrão 1)
  traduzir --reversa      traduz a reversa complementar

Exemplos:
  ara919 analisar exemplo/exemplo.fasta
  ara919 traduzir ATGGCTAAATAA
  ara919 alinhar ATGGCTAAAGGTTCT ATGGCTAAAGGTTCT

Nada sai da sua máquina: o servidor escuta só em 127.0.0.1 e não há rede,
contas nem telemetria. Sem crates externas — só a stdlib do Rust.
As sequências de exemplo são fictícias, inventadas para a demonstração.";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let comando = args.first().map(|s| s.as_str()).unwrap_or("--help");
    match comando {
        "demo" => {
            println!("ARA 919 · Biologia Computacional — demonstração (sequências fictícias)");
            for a in analises_demo() {
                print!("{}", relatorio(&a, MIN_ORF_DEMO));
            }
            println!("alinhamento global exemplo_alfa × exemplo_beta (Needleman–Wunsch):");
            print!("{}", relatorio_alinhamento(&alinhamento_demo()));
            ExitCode::SUCCESS
        }
        "analisar" => analisar_cli(&args[1..]),
        "traduzir" => traduzir_cli(&args[1..]),
        "alinhar" => alinhar_cli(&args[1..]),
        "grafico" => {
            let caminho = args
                .get(1)
                .cloned()
                .unwrap_or_else(|| "assets/grafico.svg".to_string());
            match std::fs::write(&caminho, grafico_svg()) {
                Ok(()) => {
                    println!("gráfico gravado em {}", caminho);
                    ExitCode::SUCCESS
                }
                Err(e) => {
                    eprintln!("não consegui gravar {}: {}", caminho, e);
                    ExitCode::from(2)
                }
            }
        }
        "serve" => {
            let porta = match args.get(1) {
                None => PORTA_PADRAO,
                Some(p) => match p.parse::<u16>() {
                    Ok(p) => p,
                    Err(_) => {
                        eprintln!("porta inválida: {} (padrão {})", p, PORTA_PADRAO);
                        return ExitCode::from(2);
                    }
                },
            };
            match servir(porta) {
                Ok(()) => ExitCode::SUCCESS,
                Err(e) => {
                    eprintln!("não consegui abrir o analisador em 127.0.0.1:{}: {}", porta, e);
                    ExitCode::from(2)
                }
            }
        }
        "--version" | "-V" | "version" => {
            println!("{}", VERSAO);
            ExitCode::SUCCESS
        }
        "help" | "--help" | "-h" => {
            println!("{}", AJUDA);
            ExitCode::SUCCESS
        }
        outro => {
            eprintln!("comando desconhecido: {}\n\n{}", outro, AJUDA);
            ExitCode::from(2)
        }
    }
}

fn ler_fasta(caminho: &str) -> Result<Vec<Registro>, String> {
    let texto = std::fs::read_to_string(caminho)
        .map_err(|e| format!("não consegui ler {}: {}", caminho, e))?;
    parse_fasta(&texto)
}

fn analisar_cli(args: &[String]) -> ExitCode {
    let mut arquivo: Option<String> = None;
    let mut min_orf = MIN_ORF_DEMO;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--min-orf" => {
                match args.get(i + 1).and_then(|v| v.parse::<usize>().ok()) {
                    Some(n) if n >= 6 => min_orf = n,
                    _ => {
                        eprintln!("--min-orf pede um número de nt >= 6, ex.: --min-orf 90");
                        return ExitCode::from(2);
                    }
                }
                i += 2;
            }
            flag if flag.starts_with("--") => {
                eprintln!("opção desconhecida: {}\n\n{}", flag, AJUDA);
                return ExitCode::from(2);
            }
            caminho => {
                arquivo = Some(caminho.to_string());
                i += 1;
            }
        }
    }
    let arquivo = match arquivo {
        Some(a) => a,
        None => {
            eprintln!("informe o arquivo FASTA: ara919 analisar arquivo.fasta");
            return ExitCode::from(2);
        }
    };
    match ler_fasta(&arquivo) {
        Ok(registros) => {
            println!("ARA 919 · Biologia Computacional — análise de {}", arquivo);
            for r in &registros {
                print!("{}", relatorio(&analisar(r, min_orf), min_orf));
            }
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("análise recusada: {}", e);
            ExitCode::from(2)
        }
    }
}

fn traduzir_cli(args: &[String]) -> ExitCode {
    let mut sequencia: Option<String> = None;
    let mut arquivo: Option<String> = None;
    let mut quadro = 1usize;
    let mut reversa = false;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--arquivo" => {
                arquivo = args.get(i + 1).cloned();
                if arquivo.is_none() {
                    eprintln!("--arquivo pede o caminho do FASTA");
                    return ExitCode::from(2);
                }
                i += 2;
            }
            "--quadro" => {
                match args.get(i + 1).and_then(|v| v.parse::<usize>().ok()) {
                    Some(n @ 1..=3) => quadro = n,
                    _ => {
                        eprintln!("--quadro pede 1, 2 ou 3");
                        return ExitCode::from(2);
                    }
                }
                i += 2;
            }
            "--reversa" => {
                reversa = true;
                i += 1;
            }
            flag if flag.starts_with("--") => {
                eprintln!("opção desconhecida: {}\n\n{}", flag, AJUDA);
                return ExitCode::from(2);
            }
            seq => {
                sequencia = Some(seq.to_string());
                i += 1;
            }
        }
    }
    let (rotulo, seq_bruta) = match (arquivo, sequencia) {
        (Some(caminho), _) => match ler_fasta(&caminho) {
            Ok(registros) => (
                registros[0].id.clone(),
                registros[0].sequencia.clone(),
            ),
            Err(e) => {
                eprintln!("tradução recusada: {}", e);
                return ExitCode::from(2);
            }
        },
        (None, Some(seq)) => ("sequência avulsa".to_string(), seq),
        (None, None) => {
            eprintln!("informe a sequência ou --arquivo arquivo.fasta");
            return ExitCode::from(2);
        }
    };
    let seq = match limpar_sequencia(&seq_bruta) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("tradução recusada: {}", e);
            return ExitCode::from(2);
        }
    };
    let seq = if reversa { reversa_complementar(&seq) } else { seq };
    println!(
        "{} · {} pb · quadro {}{}",
        rotulo,
        seq.len(),
        if reversa { "-" } else { "+" },
        quadro
    );
    println!("{}", traduzir(&seq, quadro - 1));
    ExitCode::SUCCESS
}

/// Um argumento de `alinhar`: arquivo .fasta/.fa existente vira o primeiro
/// registro; senão é a própria sequência.
fn sequencia_do_argumento(arg: &str) -> Result<String, String> {
    let parece_fasta = arg.ends_with(".fasta") || arg.ends_with(".fa") || arg.ends_with(".fna");
    if parece_fasta && std::path::Path::new(arg).exists() {
        let registros = ler_fasta(arg)?;
        Ok(registros[0].sequencia.clone())
    } else {
        limpar_sequencia(arg)
    }
}

fn alinhar_cli(args: &[String]) -> ExitCode {
    if args.len() != 2 {
        eprintln!("uso: ara919 alinhar SEQ1 SEQ2  (ou dois arquivos .fasta)");
        return ExitCode::from(2);
    }
    let a = sequencia_do_argumento(&args[0]);
    let b = sequencia_do_argumento(&args[1]);
    let (a, b) = match (a, b) {
        (Ok(a), Ok(b)) => (a, b),
        (Err(e), _) | (_, Err(e)) => {
            eprintln!("alinhamento recusado: {}", e);
            return ExitCode::from(2);
        }
    };
    match alinhar(&a, &b) {
        Ok(al) => {
            println!(
                "ARA 919 · alinhamento global Needleman–Wunsch ({} pb × {} pb, match +2, mismatch −1, gap −2)",
                a.len(),
                b.len()
            );
            print!("{}", relatorio_alinhamento(&al));
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("alinhamento recusado: {}", e);
            ExitCode::from(2)
        }
    }
}
