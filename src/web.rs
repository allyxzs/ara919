//! Servidor web local (só 127.0.0.1) e a página do analisador de bancada:
//! uma caixa de metal verde-escuro com visor, botões e a fita de
//! sequenciamento de papel saindo pela fenda, bases coloridas impressas.
//! Sem CDN, sem fontes externas: 100% offline, CSS/JS desenhados à mão.

use std::io::{Read, Write};
use std::net::{TcpListener, TcpStream};

use crate::exemplo::{alinhamento_demo, analises_demo, MIN_ORF_DEMO};
use crate::json::{alinhamento_json, analise_json, campo_string, escapar};
use crate::nucleo::{alinhar, analisar, fmt1, limpar_sequencia, parse_fasta, Registro};

pub const PORTA_PADRAO: u16 = 9190;
const JSON: &str = "application/json; charset=utf-8";

pub fn servir(porta: u16) -> std::io::Result<()> {
    let listener = TcpListener::bind(("127.0.0.1", porta))?;
    println!(
        "ARA 919 · Biologia Computacional — analisador em http://127.0.0.1:{}/ (Ctrl+C para fechar)",
        porta
    );
    for fluxo in listener.incoming() {
        match fluxo {
            Ok(mut s) => {
                let _ = atender(&mut s);
            }
            Err(_) => continue,
        }
    }
    Ok(())
}

fn atender(s: &mut TcpStream) -> std::io::Result<()> {
    // Lê cabeçalhos + corpo inteiro (Content-Length), com teto de 256 KiB.
    let mut dados: Vec<u8> = Vec::new();
    let mut buf = [0u8; 8192];
    let mut fim_cabecalho: Option<usize> = None;
    let mut tamanho_corpo = 0usize;
    loop {
        let lidos = s.read(&mut buf)?;
        if lidos == 0 {
            break;
        }
        dados.extend_from_slice(&buf[..lidos]);
        if dados.len() > 262_144 {
            break;
        }
        if fim_cabecalho.is_none() {
            if let Some(pos) = dados.windows(4).position(|w| w == b"\r\n\r\n") {
                fim_cabecalho = Some(pos + 4);
                let cab = String::from_utf8_lossy(&dados[..pos]).to_lowercase();
                for linha in cab.lines() {
                    if let Some(v) = linha.strip_prefix("content-length:") {
                        tamanho_corpo = v.trim().parse().unwrap_or(0);
                    }
                }
            }
        }
        if let Some(fim) = fim_cabecalho {
            if dados.len() >= fim + tamanho_corpo {
                break;
            }
        }
    }
    let pedido = String::from_utf8_lossy(&dados).to_string();
    let mut partes = pedido.split_whitespace();
    let metodo = partes.next().unwrap_or("").to_string();
    let caminho = partes.next().unwrap_or("/").to_string();
    let corpo = pedido.split("\r\n\r\n").nth(1).unwrap_or("").to_string();
    let (status, tipo, texto) = rotear(&metodo, &caminho, &corpo);
    let resposta = format!(
        "HTTP/1.1 {}\r\nContent-Type: {}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{}",
        status,
        tipo,
        texto.len(),
        texto
    );
    s.write_all(resposta.as_bytes())
}

fn erro(status: &'static str, msg: &str) -> (&'static str, &'static str, String) {
    (status, JSON, format!("{{\"erro\":\"{}\"}}", escapar(msg)))
}

/// Roteamento puro, testável sem socket: (status, content-type, corpo).
pub fn rotear(metodo: &str, caminho: &str, corpo: &str) -> (&'static str, &'static str, String) {
    let rota = caminho.split('?').next().unwrap_or(caminho);
    match (metodo, rota) {
        ("GET", "/") => ("200 OK", "text/html; charset=utf-8", pagina()),
        ("GET", "/api/health") | ("GET", "/api/saude") => (
            "200 OK",
            JSON,
            "{\"ok\":true,\"agente\":\"ara919\",\"nome\":\"Biologia Computacional\",\"porta\":9190}"
                .to_string(),
        ),
        ("GET", "/api/demo") => {
            let analises: Vec<String> = analises_demo().iter().map(analise_json).collect();
            (
                "200 OK",
                JSON,
                format!(
                    "{{\"ficticio\":true,\"registros\":[{}],\"alinhamento\":{}}}",
                    analises.join(","),
                    alinhamento_json(&alinhamento_demo())
                ),
            )
        }
        ("POST", "/api/analisar") => {
            // Aceita {"fasta":">id\nACGT"} ou {"sequencia":"ACGT"}.
            let registro = if let Some(fasta) = campo_string(corpo, "fasta") {
                match parse_fasta(&fasta) {
                    Ok(mut r) => r.remove(0),
                    Err(e) => return erro("400 Bad Request", &e),
                }
            } else if let Some(seq) = campo_string(corpo, "sequencia") {
                match limpar_sequencia(&seq) {
                    Ok(sequencia) => Registro {
                        id: "avulsa".to_string(),
                        descricao: "sequência colada na bancada".to_string(),
                        sequencia,
                    },
                    Err(e) => return erro("400 Bad Request", &e),
                }
            } else {
                return erro(
                    "400 Bad Request",
                    "envie JSON com \"sequencia\" ou \"fasta\"",
                );
            };
            ("200 OK", JSON, analise_json(&analisar(&registro, MIN_ORF_DEMO)))
        }
        ("POST", "/api/alinhar") => {
            let (a, b) = match (campo_string(corpo, "a"), campo_string(corpo, "b")) {
                (Some(a), Some(b)) => (a, b),
                _ => return erro("400 Bad Request", "envie JSON com \"a\" e \"b\""),
            };
            let (a, b) = match (limpar_sequencia(&a), limpar_sequencia(&b)) {
                (Ok(a), Ok(b)) => (a, b),
                (Err(e), _) | (_, Err(e)) => return erro("400 Bad Request", &e),
            };
            match alinhar(&a, &b) {
                Ok(al) => ("200 OK", JSON, alinhamento_json(&al)),
                Err(e) => erro("400 Bad Request", &e),
            }
        }
        _ => erro("404 Not Found", "rota não existe neste analisador"),
    }
}

/// Bases coloridas da fita: A verde, C azul, G âmbar, T vermelho, N cinza.
fn fita_html(seq: &str) -> String {
    seq.chars()
        .map(|b| {
            let classe = match b {
                'A' => "ba",
                'C' => "bc",
                'G' => "bg",
                'T' => "bt",
                _ => "bn",
            };
            format!("<span class=\"base {}\">{}</span>", classe, b)
        })
        .collect()
}

fn pagina() -> String {
    let analises = analises_demo();
    let a = &analises[0];
    let al = alinhamento_demo();
    let orf = &a.orfs[0];
    format!(
        r#"<!DOCTYPE html>
<html lang="pt-BR">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>ARA 919 · Biologia Computacional — analisador de bancada</title>
<style>
  * {{ box-sizing: border-box; }}
  body {{ margin:0; font-family: Georgia, 'Times New Roman', serif; color:#173f3a;
    background:
      repeating-linear-gradient(90deg, rgba(0,0,0,.05) 0 2px, transparent 2px 140px),
      linear-gradient(180deg,#8a6a45,#75572f 60%,#5f4525); min-height:100vh; padding:26px 16px 48px; }}
  .bancada {{ max-width:1060px; margin:0 auto; }}
  /* ---- o analisador: caixa de metal sobre a bancada ---- */
  .analisador {{ position:relative; background:linear-gradient(160deg,#1d5a4f,#123c34 70%);
    border:3px solid #0b2922; border-radius:18px 18px 10px 10px; padding:22px 26px 30px;
    box-shadow:0 18px 34px rgba(0,0,0,.45), inset 0 2px 0 rgba(255,255,255,.18); color:#e8f3ee; }}
  .parafuso {{ position:absolute; width:13px; height:13px; border-radius:50%;
    background:radial-gradient(circle at 35% 35%,#d9e6df,#6d857b 70%); box-shadow:inset 0 0 2px #000; }}
  .parafuso::after {{ content:""; position:absolute; left:1px; right:1px; top:6px; height:2px; background:#40554c; transform:rotate(38deg); }}
  .p1{{top:10px;left:10px}} .p2{{top:10px;right:10px}} .p3{{bottom:10px;left:10px}} .p4{{bottom:10px;right:10px}}
  .placa {{ display:inline-block; background:linear-gradient(180deg,#e7d9ae,#c9b478); color:#3a2f14;
    border:1px solid #8a743c; border-radius:4px; padding:5px 14px; letter-spacing:.14em;
    font-variant:small-caps; font-weight:bold; box-shadow:0 1px 3px rgba(0,0,0,.4); }}
  h1 {{ margin:12px 0 2px; font-size:31px; font-weight:normal; letter-spacing:.01em; }}
  .slogan {{ margin:0 0 16px; font-style:italic; color:#bcd8cd; }}
  .frente {{ display:flex; gap:22px; flex-wrap:wrap; align-items:stretch; }}
  .visor {{ flex:1 1 380px; background:#0a1f1a; border:3px inset #2c6b5c; border-radius:10px;
    padding:14px 18px; font-family:'Courier New',monospace; color:#8ff0c8;
    text-shadow:0 0 6px rgba(80,255,180,.45); }}
  .visor .rotulo {{ color:#4fae8c; font-size:12px; letter-spacing:.2em; }}
  .visor .grande {{ font-size:34px; line-height:1.15; }}
  .visor p {{ margin:5px 0; font-size:14px; word-break:break-all; }}
  .botoes {{ display:flex; flex-direction:column; gap:14px; justify-content:center; }}
  .botao {{ width:58px; height:58px; border-radius:50%; border:3px solid #0b2922; cursor:pointer;
    font-family:inherit; font-size:11px; letter-spacing:.06em; color:#10241e; font-weight:bold;
    box-shadow:0 4px 0 #0b2922, inset 0 2px 3px rgba(255,255,255,.6); }}
  .botao:active {{ transform:translateY(3px); box-shadow:0 1px 0 #0b2922; }}
  .b-verde {{ background:radial-gradient(circle at 35% 30%,#b9f2c9,#3fae62 75%); }}
  .b-ambar {{ background:radial-gradient(circle at 35% 30%,#ffe9b0,#e0a81e 75%); }}
  .lampada {{ width:16px; height:16px; border-radius:50%; margin:0 auto;
    background:radial-gradient(circle at 35% 35%,#ffd9d0,#d63c22 75%); box-shadow:0 0 12px rgba(255,80,50,.8); }}
  /* ---- a fita de papel saindo pela fenda ---- */
  .fenda {{ height:14px; margin:22px -6px 0; background:#071b16; border-radius:7px;
    box-shadow:inset 0 3px 6px #000, 0 1px 0 rgba(255,255,255,.15); }}
  .fita {{ margin:0 18px; background:linear-gradient(180deg,#fdf8e7,#f3ead0);
    border-left:2px dashed #cbbf9e; border-right:2px dashed #cbbf9e;
    padding:16px 20px 20px; box-shadow:0 14px 22px rgba(0,0,0,.35);
    transform:rotate(-.4deg); transform-origin:top left; }}
  .fita .cab {{ font-family:'Courier New',monospace; font-size:12px; color:#7a6a42;
    letter-spacing:.12em; border-bottom:1px solid #ddd0a8; padding-bottom:7px; margin-bottom:11px; }}
  .tira {{ font-family:'Courier New',monospace; font-size:19px; line-height:1.9; word-break:break-all; }}
  .base {{ display:inline-block; width:1.25em; text-align:center; border-radius:3px; font-weight:bold; }}
  .ba{{color:#1e7a3c;background:#dff2e2}} .bc{{color:#1d4e89;background:#dde9f7}}
  .bg{{color:#8a5d00;background:#fbeecb}} .bt{{color:#a02c1d;background:#f9ded8}}
  .bn{{color:#666;background:#e8e8e8}}
  .fita pre {{ font-family:'Courier New',monospace; font-size:14px; overflow-x:auto; margin:8px 0 0; color:#33413c; }}
  .fita .nota {{ font-size:13px; font-style:italic; color:#7a6a42; margin:10px 0 0; }}
  /* ---- prancheta de entrada sobre a bancada ---- */
  .prancheta {{ margin-top:30px; background:#f7f3e8; border-radius:6px; padding:20px 24px 24px;
    box-shadow:0 12px 24px rgba(0,0,0,.4); transform:rotate(.3deg); }}
  .prancheta h2 {{ margin:0 0 4px; font-size:20px; font-variant:small-caps; letter-spacing:.05em; }}
  .prancheta p {{ margin:4px 0 12px; font-size:14px; color:#4c5a54; }}
  label {{ display:block; font-size:13px; letter-spacing:.08em; font-variant:small-caps; margin:12px 0 5px; }}
  textarea {{ width:100%; font-family:'Courier New',monospace; font-size:14px; padding:10px;
    border:1px solid #cbbf9e; border-radius:4px; background:#fffdf4; color:#173f3a; resize:vertical; }}
  .acoes {{ display:flex; gap:12px; margin-top:16px; flex-wrap:wrap; }}
  .acoes button {{ font-family:inherit; font-size:15px; padding:10px 20px; cursor:pointer;
    background:#177e70; color:#fff; border:2px solid #0e574c; border-radius:6px;
    box-shadow:0 3px 0 #0e574c; }}
  .acoes button:active {{ transform:translateY(2px); box-shadow:0 1px 0 #0e574c; }}
  .acoes button.sec {{ background:#f3ead0; color:#173f3a; border-color:#c9b478; box-shadow:0 3px 0 #c9b478; }}
  #saida {{ margin-top:16px; font-family:'Courier New',monospace; font-size:14px; white-space:pre-wrap;
    word-break:break-all; background:#0a1f1a; color:#8ff0c8; border-radius:8px; padding:14px 16px; display:none; }}
  .rodape {{ text-align:center; color:#e8dcc0; font-size:13px; font-style:italic; margin-top:26px; }}
</style>
</head>
<body>
<div class="bancada">
  <section class="analisador">
    <span class="parafuso p1"></span><span class="parafuso p2"></span>
    <span class="parafuso p3"></span><span class="parafuso p4"></span>
    <span class="placa">ARA 919 · bancada local</span>
    <h1>Biologia Computacional</h1>
    <p class="slogan">genomas, proteínas e vida em dados — a fita sai da máquina, nada sai da sua máquina</p>
    <div class="frente">
      <div class="visor">
        <div class="rotulo">VISOR · EXEMPLO_ALFA (FICTÍCIO)</div>
        <div class="grande">GC {gc}%</div>
        <p>{comp} pb · A {na} · C {nc} · G {ng} · T {nt}</p>
        <p>ORF quadro +{quadro} · {inicio}–{fim} · {nt_orf} nt</p>
        <p>proteína: {proteina}</p>
        <p>alinhamento alfa×beta: score {score} · identidade {ident}% · {gaps} gap</p>
      </div>
      <div class="botoes">
        <div class="lampada" title="ligado, só em 127.0.0.1:9190"></div>
        <button class="botao b-verde" onclick="rodarDemo()">DEMO</button>
        <button class="botao b-ambar" onclick="document.getElementById('seq').focus()">COLAR<br>DNA</button>
      </div>
    </div>
    <div class="fenda"></div>
  </section>

  <section class="fita" aria-label="fita de sequenciamento impressa">
    <div class="cab">FITA DE SEQUENCIAMENTO · EXEMPLO_ALFA · SEQUÊNCIA FICTÍCIA DE DEMONSTRAÇÃO</div>
    <div class="tira" id="tira">{tira}</div>
    <pre id="alin">{alin_a}
{alin_m}
{alin_b}</pre>
    <p class="nota">A verde · C azul · G âmbar · T vermelho — o alinhamento acima é alfa × beta
    (Needleman–Wunsch, match +2, mismatch −1, gap −2): a deleção de 1 base aparece como espaço.</p>
  </section>

  <section class="prancheta">
    <h2>Prancheta da bancada</h2>
    <p>Cole uma sequência (A, C, G, T, U, N) ou um FASTA inteiro. A análise roda
    aqui mesmo, na API local — nenhuma base viaja para a nuvem.</p>
    <label for="seq">sequência ou FASTA</label>
    <textarea id="seq" rows="4">&gt;minha_amostra
TTTATGGCTAAAGGTTCTGATCGTGAATTTGGCCATATCGGTAAATAAGGGCCC</textarea>
    <label for="seq2">segunda sequência (só para alinhar)</label>
    <textarea id="seq2" rows="2">TTTATGGCTAAAGGTTCTGATCGTGAATTTGCCATATCGGTAAATAAGGGCCC</textarea>
    <div class="acoes">
      <button onclick="analisar()">Analisar (GC · ORFs · tradução)</button>
      <button class="sec" onclick="alinhar()">Alinhar as duas</button>
    </div>
    <div id="saida"></div>
  </section>
  <p class="rodape">ARA 919 · 100% local em 127.0.0.1:9190 · sequências de exemplo fictícias ·
  tabela de códons padrão · sem rede, sem contas, sem telemetria</p>
</div>
<script>
const saida = document.getElementById('saida');
function mostrar(texto) {{ saida.style.display = 'block'; saida.textContent = texto; }}
function pintarFita(seq) {{
  const cores = {{A:'ba',C:'bc',G:'bg',T:'bt'}};
  document.getElementById('tira').innerHTML = [...seq].map(
    b => '<span class="base ' + (cores[b] || 'bn') + '">' + b + '</span>').join('');
}}
async function postar(rota, dados) {{
  const r = await fetch(rota, {{method:'POST', headers:{{'Content-Type':'application/json'}},
    body: JSON.stringify(dados)}});
  const j = await r.json();
  if (!r.ok) throw new Error(j.erro || ('HTTP ' + r.status));
  return j;
}}
async function rodarDemo() {{
  try {{
    const j = await (await fetch('/api/demo')).json();
    const a = j.registros[0], al = j.alinhamento;
    pintarFita(a.sequencia);
    document.getElementById('alin').textContent =
      al.a_alinhada + '\n' + al.marcadores + '\n' + al.b_alinhada;
    mostrar('demo fictícia: ' + a.id + ' · ' + a.comprimento + ' pb · GC ' + a.gc_pct_texto +
      '\nORFs: ' + a.orfs.map(o => o.fita + o.quadro + ' ' + o.inicio + '–' + o.fim + ' ' + o.proteina).join(' · ') +
      '\nalinhamento: score ' + al.score + ' · identidade ' + al.identidade_pct_texto);
  }} catch (e) {{ mostrar('erro: ' + e.message); }}
}}
async function analisar() {{
  const bruto = document.getElementById('seq').value.trim();
  try {{
    const j = await postar('/api/analisar',
      bruto.startsWith('>') ? {{fasta: bruto}} : {{sequencia: bruto}});
    pintarFita(j.sequencia);
    mostrar(j.id + ' · ' + j.comprimento + ' pb · GC ' + j.gc_pct_texto +
      '\ncomposição: A ' + j.composicao.a + ' · C ' + j.composicao.c +
      ' · G ' + j.composicao.g + ' · T ' + j.composicao.t + ' · N ' + j.composicao.n +
      '\nORFs (mín. 30 nt): ' + (j.orfs.length
        ? j.orfs.map(o => 'fita ' + o.fita + ' quadro ' + o.quadro + ' · ' + o.inicio + '–' + o.fim +
            ' · ' + o.comprimento + ' nt · ' + o.proteina).join('\n  ')
        : 'nenhuma') +
      '\ntradução quadro +1: ' + j.traducao_quadro1);
  }} catch (e) {{ mostrar('erro: ' + e.message); }}
}}
async function alinhar() {{
  try {{
    const j = await postar('/api/alinhar', {{
      a: document.getElementById('seq').value.replace(/^>.*$/m, ''),
      b: document.getElementById('seq2').value}});
    document.getElementById('alin').textContent =
      j.a_alinhada + '\n' + j.marcadores + '\n' + j.b_alinhada;
    mostrar('score ' + j.score + ' · identidades ' + j.identidades + '/' + j.colunas +
      ' (' + j.identidade_pct_texto + ') · gaps ' + j.gaps +
      '\n' + j.a_alinhada + '\n' + j.marcadores + '\n' + j.b_alinhada);
  }} catch (e) {{ mostrar('erro: ' + e.message); }}
}}
</script>
</body>
</html>
"#,
        gc = fmt1(a.gc_pct),
        comp = a.composicao.total(),
        na = a.composicao.a,
        nc = a.composicao.c,
        ng = a.composicao.g,
        nt = a.composicao.t,
        quadro = orf.quadro,
        inicio = orf.inicio,
        fim = orf.fim,
        nt_orf = orf.comprimento,
        proteina = orf.proteina,
        score = al.score,
        ident = fmt1(al.identidade_pct()),
        gaps = al.gaps,
        tira = fita_html(&a.sequencia),
        alin_a = al.a_alinhada,
        alin_m = al.marcadores,
        alin_b = al.b_alinhada,
    )
}
