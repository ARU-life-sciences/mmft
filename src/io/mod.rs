//! Reading and writing sequence files.
//!
//! [`fasta`] reads records in order; [`scan`] summarises them on every
//! core, and [`pieces`] hands FASTA records to every core in pieces;
//! [`fai`] reads regions through an index; [`output`] writes FASTA,
//! FASTQ and tables; [`input`] opens files and sniffs compression;
//! [`bgzf`] does blocked gzip on several threads; [`flat`] parses GenBank
//! and EMBL.

pub mod bgzf;
pub mod fai;
pub mod fasta;
pub mod flat;
mod gzip;
mod inflate;
pub mod input;
pub mod output;
pub mod pieces;
pub mod progress;
pub mod scan;
