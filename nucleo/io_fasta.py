"""Lectura, escritura y descarga de secuencias en formato FASTA."""
import os

CARPETA_DATOS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "datos")
FASTA_LOCAL = os.path.join(CARPETA_DATOS, "NC_001416.1_lambda.fasta")


def limpiar(secuencia):
    """Pasa a mayúsculas y conserva solo A, C, G y T."""
    return "".join(b for b in secuencia.upper() if b in "ACGT")


def leer_fasta(ruta):
    """Devuelve (secuencia, identificador) del primer registro del archivo."""
    nombre, partes = None, []
    with open(ruta, encoding="utf-8") as f:
        for linea in f:
            linea = linea.strip()
            if linea.startswith(">"):
                if nombre is not None:
                    break
                nombre = linea[1:].split()[0] if len(linea) > 1 else "sin_nombre"
            elif linea:
                partes.append(linea)
    if not partes:
        raise ValueError("El archivo no contiene ninguna secuencia en formato FASTA.")
    return limpiar("".join(partes)), nombre or "sin_nombre"


def guardar_fasta(registros, ruta, ancho=70):
    """registros: lista de (nombre, secuencia)."""
    with open(ruta, "w", encoding="utf-8") as f:
        for nombre, sec in registros:
            f.write(f">{nombre}\n")
            for i in range(0, len(sec), ancho):
                f.write(sec[i:i + ancho] + "\n")


def descargar_ncbi(acceso, correo):
    """Descarga una secuencia de NCBI con Biopython y la guarda en datos/."""
    from Bio import Entrez, SeqIO
    Entrez.email = correo
    with Entrez.efetch(db="nucleotide", id=acceso, rettype="fasta", retmode="text") as h:
        registro = SeqIO.read(h, "fasta")
    sec = limpiar(str(registro.seq))
    nombre = "".join(c for c in acceso if c.isalnum() or c in "._-")
    guardar_fasta([(registro.id, sec)], os.path.join(CARPETA_DATOS, nombre + ".fasta"))
    return sec, registro.id
