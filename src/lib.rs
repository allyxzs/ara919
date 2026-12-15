//! ARA 919 · Biologia Computacional — genomas, proteínas e vida em dados.
//!
//! Ferramenta 100% local e determinística: parser FASTA, conteúdo GC,
//! busca de ORFs nos 6 quadros de leitura, tradução pela tabela de códons
//! padrão e alinhamento global Needleman–Wunsch para sequências pequenas.
//! Só stdlib: nenhuma crate externa, nenhuma rede (o servidor escuta
//! apenas em 127.0.0.1). As sequências de exemplo são fictícias.

pub mod exemplo;
pub mod grafico;
pub mod json;
pub mod nucleo;
pub mod web;
