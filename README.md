![ARA 919 em ação: a fita de sequenciamento saindo do analisador de bancada](assets/demo.gif)

# <img src="assets/logo.svg" width="96" alt="Logo do ARA 919: analisador de bancada com fita de sequenciamento"> ARA 919 · Biologia Computacional

**Genomas, proteínas e vida em dados — a fita sai da máquina, nada sai da sua máquina.**

Um analisador de bancada 100% local, em Rust e só com a stdlib (nenhuma crate
externa): lê arquivos FASTA, mede o conteúdo GC, procura ORFs nos 6 quadros de
leitura, traduz DNA em proteína pela tabela de códons padrão e alinha duas
sequências com Needleman–Wunsch. Sem rede, sem nuvem, sem contas — suas
sequências nunca deixam o computador.

> **Honestidade científica:** as sequências de exemplo (`exemplo_alfa` e
> `exemplo_beta`) são **fictícias**, inventadas para a demonstração — não são
> genes reais. É uma ferramenta de bancada para sequências pequenas e estudo,
> não um pipeline genômico de produção nem um serviço de previsão.

![O analisador de bancada com a fita impressa e a leitura dos dados da demo](assets/print.png)

## O que faz

- **Parser FASTA** de verdade: vários registros, descrição após o id,
  comentários com `;`, linhas em branco, bases minúsculas, `U` virando `T`,
  `N` como base desconhecida — e erros claros (sequência antes do `>`,
  cabeçalho vazio, letra inválida) em vez de resultado silenciosamente errado.
- **Composição e conteúdo GC**: contagem de A/C/G/T/N e
  GC% = (G+C)/(A+C+G+T) × 100 (o `N` fica fora do denominador), também em
  janelas deslizantes para o gráfico.
- **ORFs nos 6 quadros**: do `ATG` até o primeiro códon de parada
  (`TAA`/`TAG`/`TGA`) no mesmo quadro, nos 3 quadros da fita direta e nos 3
  da reversa complementar, com coordenadas 1-based mapeadas de volta para a
  sequência original e a proteína traduzida.
- **Tradução** pela tabela de códons padrão (NCBI `transl_table=1`):
  quadros +1/+2/+3 ou fita reversa; códon com `N` vira `X`, códon final
  incompleto é descartado, parada é `*`.
- **Alinhamento global Needleman–Wunsch** para sequências pequenas
  (match +2, mismatch −1, gap −2, penalidade linear), com traceback
  determinístico, score, identidades, gaps e identidade em %.
  Teto de ≈2000 × 2000 pb para não estourar a memória com genomas inteiros.

## Exemplo real (a demo)

As sequências fictícias de [`exemplo/exemplo.fasta`](exemplo/exemplo.fasta) —
`exemplo_alfa` (54 pb) e `exemplo_beta`, a mesma fita com uma deleção de
1 base (53 pb). Saída conferida de `./bin/ara919 demo`:

```text
ARA 919 · Biologia Computacional — demonstração (sequências fictícias)
> exemplo_alfa — sequencia ficticia de demonstracao (nao e um gene real)
  comprimento: 54 pb · A 14 · C 9 · G 14 · T 17 · N 0
  conteúdo GC: 42,6% (23/54 bases definidas)
  ORFs (6 quadros, mínimo 30 nt): 1
    fita + quadro 1 · 4–48 · 45 nt · MAKGSDREFGHIGK*
  tradução quadro +1: FMAKGSDREFGHIGK*GP
> exemplo_beta — variante ficticia com uma delecao de 1 base
  comprimento: 53 pb · A 14 · C 9 · G 13 · T 17 · N 0
  conteúdo GC: 41,5% (22/53 bases definidas)
  ORFs (6 quadros, mínimo 30 nt): 0
  tradução quadro +1: FMAKGSDREFAISVNKG
alinhamento global exemplo_alfa × exemplo_beta (Needleman–Wunsch):
  score 104 · identidades 53/54 (98,1%) · gaps 1
  TTTATGGCTAAAGGTTCTGATCGTGAATTTGGCCATATCGGTAAATAAGGGCCC
  |||||||||||||||||||||||||||||| |||||||||||||||||||||||
  TTTATGGCTAAAGGTTCTGATCGTGAATTT-GCCATATCGGTAAATAAGGGCCC
```

Repare no efeito da deleção: ela desloca o quadro de leitura da `beta`, o
códon de parada some do quadro +1 e a ORF desaparece — é exatamente o tipo de
coisa que o alinhamento (1 gap, 98,1% de identidade) ajuda a enxergar.

![Gráfico gerado pelo próprio código: composição, GC em janelas e mapa da ORF](assets/grafico.svg)

O `assets/grafico.svg` acima é gerado pelo próprio agente (comando `grafico`),
de forma determinística byte a byte: barras de composição, GC% em janelas de
9 pb (passo 3) e o mapa da ORF 4–48 sobre a fita.

## Como rodar (CLI)

Requer apenas o Rust estável (`cargo`). Nenhuma dependência é baixada.

```sh
./bin/ara919 demo                              # demonstração fictícia acima
./bin/ara919 analisar exemplo/exemplo.fasta    # GC, composição, ORFs, tradução
./bin/ara919 analisar meu.fasta --min-orf 90   # ORF mínima de 90 nt (padrão: 30)
./bin/ara919 traduzir ATGGCTAAATAA             # -> MAK*
./bin/ara919 traduzir --arquivo meu.fasta --quadro 2
./bin/ara919 traduzir ATGGCTAAATAA --reversa   # traduz a reversa complementar
./bin/ara919 alinhar ATGGCTAAAGGTTCT ATGGCTAAAGGTTCT
./bin/ara919 alinhar a.fasta b.fasta           # primeiro registro de cada arquivo
./bin/ara919 grafico assets/grafico.svg        # regenera o gráfico
./bin/ara919 serve                             # interface web (porta 9190)
./bin/ara919 --version                         # ara919 1.0.0
./bin/ara919 --help
```

O lançador `bin/ara919` usa `target/release/ara919` se ele já existir; senão
compila e roda com `cargo run --release`. Atalhos no `Makefile`:
`make build`, `make test`, `make demo`, `make grafico`, `make serve`,
`make assets`, `make check`, `make clean`.

## Interface web

```sh
./bin/ara919 serve        # http://127.0.0.1:9190/
```

O analisador de bancada: caixa de metal verde-escuro com placa de latão,
visor mostrando o GC da demo, botões físicos e a **fita de sequenciamento de
papel saindo pela fenda**, com as bases coloridas (A verde, C azul, G âmbar,
T vermelho) e o alinhamento alfa × beta impresso nela. Na prancheta abaixo,
cole uma sequência ou um FASTA inteiro e analise/alinhes pela API local — a
fita é reimpressa com as suas bases. HTML/CSS/JS inline, sem CDN e sem fonte
externa: funciona totalmente offline. O servidor escuta **só em 127.0.0.1**.

## API JSON (local)

| Rota | Método | O que devolve |
| --- | --- | --- |
| `/api/health` | GET | `{"ok":true,"agente":"ara919","nome":"Biologia Computacional","porta":9190}` |
| `/api/demo` | GET | análise dos dois registros fictícios + alinhamento |
| `/api/analisar` | POST | `{"sequencia":"ACGT..."}` ou `{"fasta":">id\nACGT"}` → composição, GC, ORFs, tradução |
| `/api/alinhar` | POST | `{"a":"ACGT","b":"AGT"}` → alinhamento, score, identidade, gaps |

```sh
curl http://127.0.0.1:9190/api/health
curl http://127.0.0.1:9190/api/demo
curl -X POST http://127.0.0.1:9190/api/analisar \
  -H 'Content-Type: application/json' \
  -d '{"sequencia":"TTTATGGCTAAAGGTTCTGATCGTGAATTTGGCCATATCGGTAAATAAGGGCCC"}'
curl -X POST http://127.0.0.1:9190/api/alinhar \
  -H 'Content-Type: application/json' -d '{"a":"ACGT","b":"AGT"}'
```

Erros de entrada (base inválida, FASTA malformado, sequência grande demais
para alinhar) voltam como `400` com `{"erro":"..."}` explicando o problema.

## Testes

```sh
cargo test        # ou: make test
make check        # testes + grafico regenerado e conferido byte a byte
```

17 testes de integração cobrem o núcleo (parser FASTA e seus erros, GC e
janelas, reversa complementar, tabela de códons, ORF na fita direta e na
reversa com coordenadas mapeadas, Needleman–Wunsch), a demo com os valores
exatos acima, o gráfico determinístico, a CLI (`demo`, `analisar`, `traduzir`,
`alinhar`, `--version`, `--help`) e o servidor (`/api/health`, `/api/demo`,
`/api/analisar`, `/api/alinhar` e a página). O CI (`.github/workflows/ci.yml`,
ubuntu-24.04) roda testes, build release, demo e o diff do gráfico.

## Privacidade

Tudo roda na sua máquina: sem rede externa, sem nuvem, sem contas, sem
telemetria e sem crates de terceiros — só a biblioteca padrão do Rust. O
servidor web escuta apenas em `127.0.0.1:9190`. Suas sequências, reais ou de
estudo, não saem do computador.

## Licença

[MIT](LICENSE) — Copyright (c) 2026 allyxzs.
