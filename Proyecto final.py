#Proyecto final

#(4 puntos) - es forzoso hacerlo 
#Dado un fasta, encontrar todas las potenciales proteínas pequeñas, que cumplan:


CODON_TABLE = {
    'ATA': 'I', 'ATC': 'I', 'ATT': 'I', 'ATG': 'M',
    'ACA': 'T', 'ACC': 'T', 'ACG': 'T', 'ACT': 'T',
    'AAC': 'N', 'AAT': 'N', 'AAA': 'K', 'AAG': 'K',
    'AGC': 'S', 'AGT': 'S', 'AGA': 'R', 'AGG': 'R',
    'CTA': 'L', 'CTC': 'L', 'CTG': 'L', 'CTT': 'L',
    'CCA': 'P', 'CCC': 'P', 'CCG': 'P', 'CCT': 'P',
    'CAC': 'H', 'CAT': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'CGA': 'R', 'CGC': 'R', 'CGG': 'R', 'CGT': 'R',
    'GTA': 'V', 'GTC': 'V', 'GTG': 'V', 'GTT': 'V',
    'GCA': 'A', 'GCC': 'A', 'GCG': 'A', 'GCT': 'A',
    'GAC': 'D', 'GAT': 'D', 'GAA': 'E', 'GAG': 'E',
    'GGA': 'G', 'GGC': 'G', 'GGG': 'G', 'GGT': 'G',
    'TCA': 'S', 'TCC': 'S', 'TCG': 'S', 'TCT': 'S',
    'TTC': 'F', 'TTT': 'F', 'TTA': 'L', 'TTG': 'L',
    'TAC': 'Y', 'TAT': 'Y', 'TAA': '*', 'TAG': '*',
    'TGC': 'C', 'TGT': 'C', 'TGA': '*', 'TGG': 'W',
}

STOP_CODONS = {'TAA', 'TAG', 'TGA'}


def leer_fasta(ruta_archivo):
    secuencias = {}
    encabezado = None
    partes = []

    with open(ruta_archivo, 'r', encoding='utf-8') as archivo:
        for linea in archivo:
            linea = linea.strip()
            if not linea:
                continue
            if linea.startswith('>'):
                if encabezado is not None:
                    secuencias[encabezado] = ''.join(partes).upper()
                encabezado = linea[1:].split()[0]
                partes = []
            else:
                partes.append(linea)
        if encabezado is not None:
            secuencias[encabezado] = ''.join(partes).upper()

    return secuencias


# 1. Inician con ATG

def encontrar_inicios_atg(secuencia):
    posiciones_atg = []
    for i in range(len(secuencia) - 2):
        if secuencia[i:i + 3] == 'ATG':
            posiciones_atg.append(i)
    return posiciones_atg


# 2. Terminan con TAA, TAG, TGA en el mismo marco de lectura (la longitud debe ser múltiplo de 3)

def extraer_candidatos_en_marco(secuencia, posiciones_atg):
    candidatos = []
    for inicio in posiciones_atg:
        for pos_stop in range(inicio + 3, len(secuencia) - 2, 3):
            codon = secuencia[pos_stop:pos_stop + 3]
            if codon in STOP_CODONS:
                orf = secuencia[inicio:pos_stop + 3]
                candidatos.append({
                    'inicio_0based': inicio,
                    'inicio_1based': inicio + 1,
                    'fin_1based': pos_stop + 3,
                    'orf': orf
                })
                break
    return candidatos


# 3. Tienen tamaño entre 30 y 90 nucleótidos

def filtrar_por_longitud(candidatos, min_nt=30, max_nt=90):
    filtrados = []
    for item in candidatos:
        longitud = len(item['orf'])
        if min_nt <= longitud <= max_nt:
            item['longitud_nt'] = longitud
            filtrados.append(item)
    return filtrados


def traducir_proteina(orf):
    aminoacidos = []
    for i in range(0, len(orf) - 3, 3):
        codon = orf[i:i + 3]
        aminoacidos.append(CODON_TABLE.get(codon, 'X'))
    return ''.join(aminoacidos)


# (6 puntos) c. Checar si las proteínas tienen los promotores TATA (10bp antes) y TTGACA (35bp antes) en 50bp antes de su inicio

def checar_promotores(secuencia, inicio_atg, tolerancia=5):
    inicio_ventana = max(0, inicio_atg - 50)
    ventana_50 = secuencia[inicio_ventana:inicio_atg]
    largo = len(ventana_50)

    pos_ttgaca = ventana_50.find('TTGACA')
    pos_tata = ventana_50.rfind('TATA')

    dist_35 = (largo - pos_ttgaca) if pos_ttgaca != -1 else None
    dist_10 = (largo - pos_tata) if pos_tata != -1 else None

    cerca_35 = dist_35 is not None and abs(dist_35 - 35) <= tolerancia
    cerca_10 = dist_10 is not None and abs(dist_10 - 10) <= tolerancia

    if cerca_35 and cerca_10:
        return f"Promotores:SI(TTGACA:-{dist_35}bp,TATA:-{dist_10}bp)"
    elif dist_35 is not None or dist_10 is not None:
        partes = []
        if dist_35 is not None:
            estado_35 = "cerca_-35" if cerca_35 else "fuera_-35"
            partes.append(f"TTGACA:-{dist_35}bp[{estado_35}]")
        if dist_10 is not None:
            estado_10 = "cerca_-10" if cerca_10 else "fuera_-10"
            partes.append(f"TATA:-{dist_10}bp[{estado_10}]")
        return f"Promotores:PARCIAL({','.join(partes)})"
    return "Promotores:NO"


# (4 puntos) d. Checar si tienen secuencia Kozak o Shine-Dalgarno

def checar_kozak_shine_dalgarno(secuencia, inicio_atg):
    hallazgos = []

    # Shine-Dalgarno (procariotas): motivo rico en purinas (4 a 20 bp antes del ATG)
    ventana_sd = secuencia[max(0, inicio_atg - 20):max(0, inicio_atg - 3)]
    motivos_sd = ('AGGAGG', 'GGAGG', 'AGGAG')
    if any(motivo in ventana_sd for motivo in motivos_sd):
        hallazgos.append("Shine-Dalgarno")

    # Kozak (eucariotas): consenso (-6 a +4 respecto a la 'A' de ATG) o posiciones clave (-3 purina, +4 G)
    if inicio_atg >= 6 and (inicio_atg + 4) <= len(secuencia):
        contexto_kozak = secuencia[inicio_atg - 6:inicio_atg + 4]
        base_menos_3 = secuencia[inicio_atg - 3]
        base_mas_4 = secuencia[inicio_atg + 3]

        if contexto_kozak in ('GCCACCATGG', 'GCCGCCATGG'):
            hallazgos.append("Kozak(consenso)")
        elif base_menos_3 in ('A', 'G') and base_mas_4 == 'G':
            hallazgos.append("Kozak(fuerte:-3R/+4G)")

    if hallazgos:
        return f"Motivo:{'+'.join(hallazgos)}"
    return "Motivo:NO"


# Imprimir todas las proteínas traducidas en un archivo FASTA

def guardar_proteinas_fasta(secuencias_entrada, archivo_salida):
    total = 0
    with open(archivo_salida, 'w', encoding='utf-8') as salida:
        for seq_id, secuencia in secuencias_entrada.items():
            inicios = encontrar_inicios_atg(secuencia)
            candidatos = extraer_candidatos_en_marco(secuencia, inicios)
            validos = filtrar_por_longitud(candidatos, min_nt=30, max_nt=90)

            for idx, item in enumerate(validos, start=1):
                proteina = traducir_proteina(item['orf'])
                info_promotores = checar_promotores(secuencia, item['inicio_0based'])
                info_motivos = checar_kozak_shine_dalgarno(secuencia, item['inicio_0based'])

                total += 1
                encabezado = (
                    f">{seq_id}_sORF_{idx} "
                    f"pos:{item['inicio_1based']}-{item['fin_1based']} "
                    f"len:{item['longitud_nt']}nt | "
                    f"{info_promotores} | {info_motivos}"
                )
                salida.write(f"{encabezado}\n{proteina}\n")

    print(f"Listo: se escribieron {total} proteínas en '{archivo_salida}'.")


if __name__ == "__main__":
    datos = leer_fasta("entrada.fasta")
    guardar_proteinas_fasta(datos, "proteinas_pequenas.fasta")