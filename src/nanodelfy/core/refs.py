"""Builds the edited (post-deletion) reference from the WT FASTA."""
from __future__ import annotations
import io
from pathlib import Path
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq


def decode_fasta_bytes(data: bytes) -> str:
    """Decodes FASTA content tolerantly.

    Accepts UTF-8, UTF-16 (with BOM, typical of Windows Notepad) and, as
    a last resort, latin-1/cp1252 (accents, typographic quotes or other
    characters pasted from Word). Previously, a FASTA saved on Windows
    made the analysis fail with a UnicodeDecodeError.
    """
    if data.startswith(b"\xff\xfe") or data.startswith(b"\xfe\xff"):
        return data.decode("utf-16")
    try:
        return data.decode("utf-8-sig")
    except UnicodeDecodeError:
        return data.decode("latin-1")


def parse_first_fasta_record(path):
    """Returns the first record of a FASTA file, with robust decoding."""
    text = decode_fasta_bytes(Path(path).read_bytes())
    if not text.lstrip().startswith(">"):
        raise ValueError(
            f"File '{path}' does not look like a valid FASTA: it must "
            "start with '>'. If you pasted the sequence from Word or "
            "similar, save it as plain text (.fa/.txt) and try again."
        )
    return next(SeqIO.parse(io.StringIO(text), "fasta"))


def write_fasta_index(fa: Path):
    """Pure-Python FAI index, without samtools or WSL."""
    rows = []
    name = None
    length = 0
    offset = bases_per_line = bytes_per_line = 0
    with open(fa, "rb") as f:
        while True:
            linea = f.readline()
            if not linea:
                break
            if linea.startswith(b">"):
                if name is not None:
                    rows.append((name, length, offset, bases_per_line, bytes_per_line))
                name = decode_fasta_bytes(linea[1:].split()[0])
                length = 0
                offset = f.tell()
                bases_per_line = bytes_per_line = 0
            else:
                bases = len(linea.rstrip(b"\r\n"))
                if not bases_per_line and bases:
                    bases_per_line, bytes_per_line = bases, len(linea)
                length += bases
    if name is not None:
        rows.append((name, length, offset, bases_per_line, bytes_per_line))
    Path(str(fa) + ".fai").write_text(
        "".join("\t".join(map(str, row)) + "\n" for row in rows),
        encoding="utf-8")


def build_edited_reference(wt_fa: Path, edit_fa: Path,
                           deletion_start: int, deletion_end: int) -> dict:
    """
    Applies the deletion [deletion_start, deletion_end] (1-based,
    inclusive) to the WT amplicon and saves the result to edit_fa.
    Returns a dict of statistics.
    """
    rec = parse_first_fasta_record(wt_fa)
    seq = str(rec.seq).upper()
    wt_len = len(seq)

    if not (1 <= deletion_start < deletion_end <= wt_len):
        raise ValueError(
            f"Invalid coordinates: start={deletion_start}, end={deletion_end}, "
            f"WT length={wt_len}. They must satisfy 1 <= start < end <= length."
        )

    ds, de = deletion_start, deletion_end
    edit_seq = seq[:ds - 1] + seq[de:]
    expected = wt_len - (de - ds + 1)
    assert len(edit_seq) == expected

    edit_rec = SeqRecord(
        Seq(edit_seq),
        id=f"{rec.id}_EDIT_del{ds}_{de}",
        description=f"WT with a {de - ds + 1} nt deletion between positions {ds}-{de}",
    )
    SeqIO.write([edit_rec], str(edit_fa), "fasta")

    # Index both FASTA files without external programs.
    for fa in (wt_fa, edit_fa):
        write_fasta_index(fa)

    return {
        "wt_length": wt_len,
        "deletion_size": de - ds + 1,
        "edit_length": len(edit_seq),
        "wt_id": rec.id,
        "edit_id": edit_rec.id,
    }
