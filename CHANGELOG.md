# Changelog

## 1.0.0 — 2026-12-15

- Lançamento inicial do ARA 919 · Biologia Computacional, ferramenta local
  e privada em Rust (só stdlib, nenhuma crate externa).
- Parser FASTA com erros claros, composição de bases e conteúdo GC
  (total e em janelas deslizantes).
- Busca de ORFs nos 6 quadros de leitura (ATG até a primeira parada),
  com coordenadas mapeadas na sequência original.
- Tradução pela tabela de códons padrão (quadros +1/+2/+3 e reversa
  complementar).
- Alinhamento global Needleman–Wunsch para sequências pequenas
  (match +2, mismatch −1, gap −2), com traceback e identidade.
- CLI: `demo`, `analisar`, `traduzir`, `alinhar`, `grafico`, `serve`,
  `--version`/`--help`.
- Interface web do analisador de bancada em `http://127.0.0.1:9190/`,
  com fita de sequenciamento e API JSON local (`/api/health`,
  `/api/demo`, `/api/analisar`, `/api/alinhar`).
- Sequências de exemplo fictícias em `exemplo/exemplo.fasta`.
