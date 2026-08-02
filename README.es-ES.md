# optDNTRA: Optimización de Ensamblaje de Transcriptoma RNA-seq De Novo

## Visión General

`optDNTRA` es una herramienta de línea de comandos integral diseñada para optimizar ensamblajes de transcriptomas generados por ensambladores de RNA-seq (por ejemplo, Trinity). Agiliza el procesamiento de datos tanto para conjuntos de datos de RNA-seq de extremo simple como emparejados, y proporciona amplias capacidades de control de calidad y evaluación. La herramienta está completamente integrada con Snakemake, garantizando flujos de trabajo reproducibles y escalables.

![Diagrama del Flujo de Trabajo](optDNTRA_pipeline.png)

## Instalación

Para instalar las dependencias necesarias para `optDNTRA`, recomendamos utilizar [Mamba](https://github.com/mamba-org/mamba), un gestor de paquetes rápido y robusto que sirve como reemplazo directo para Conda. Mamba acelera significativamente el proceso de instalación y maneja la resolución compleja de dependencias de manera más eficiente.

Para configurar `optDNTRA`, primero asegúrese de tener Mamba instalado. Luego, clone el repositorio y cree un entorno como se muestra a continuación:

```bash
git clone https://github.com/zywu2002/optDNTRA.git
cd optDNTRA
mamba env create -f environment.yml
mamba activate optDNTRA
export PATH=/ruta/a/directorio/optDNTRA:$PATH
```

## Uso

> [!NOTE]
> Antes de ejecutar el pipeline de Snakemake de `optDNTRA`, necesita configurar el archivo `defaults.yml`. Este archivo define las rutas y parámetros necesarios para el flujo de trabajo.

A continuación se presenta un resumen de los argumentos de línea de comandos disponibles:

```
$ optDNTRA.py -h


uso: optDNTRA.py [-h] -c defaults.yml -t transcripts.fasta [-f reads.fq] [-1 reads_1.fq] [-2 reads_2.fq] [-s samples.tab] [-o optDNTRA_out] [-r reference.fasta] [-se] [-ss {F,R,RF,FR}] [--trim] [--qc] [--buscoAsmt] [--omarkAsmt] [--emapperAnno] [-v] [-p THREADS] [--snakemakeOptions SNAKEMAKEOPTIONS]


optDNTRA: Optimización de Ensamblaje de Transcriptoma RNA-seq De Novo


Para datos de entrada de RNA-seq:
    Si Están emparejados:
        -1 <string>, --left <string>         Lecturas izquierdas para datos de RNA-seq emparejados (.fq, .fastq, .fq.gz, .fastq.gz)
        -2 <string>, --right <string>        Lecturas derechas para datos de RNA-seq emparejados (.fq, .fastq, .fq.gz, .fastq.gz)
    O De extremo simple:
        -f <string>, --fastq <string>        Lecturas de RNA-seq de extremo simple (.fq, .fastq, .fq.gz, .fastq.gz)
    O
        -s <string>, --sampleSheet <string>  Archivo de metadatos de muestras para análisis multi-muestra (delimitado por tabulaciones)
        Ejemplo:
            cond_A    cond_A_rep1    A_rep1_left.fq    A_rep1_right.fq
            cond_A    cond_A_rep2    A_rep2_left.fq    A_rep2_right.fq
            cond_B    cond_B_rep1    B_rep1_left.fq    B_rep1_right.fq
            cond_B    cond_B_rep2    B_rep2_left.fq    B_rep2_right.fq
        Para extremo simple, elimine la cuarta columna en el archivo de texto.


opciones:
  -h, --help            muestra este mensaje de ayuda y sale
  -c defaults.yml, --config defaults.yml
                        Archivo de configuración para parámetros del flujo de trabajo (formato YAML)
  -t transcripts.fasta, --transcript transcripts.fasta
                        Archivo de ensamblaje de transcriptomas de entrada (.fa, .fasta)
  -f reads.fq, --fastq reads.fq
                        Lecturas de RNA-seq de extremo simple (.fq, .fastq, .fq.gz, .fastq.gz)
  -1 reads_1.fq, --left reads_1.fq
                        Lecturas izquierdas para datos de RNA-seq emparejados (.fq, .fastq, .fq.gz, .fastq.gz)
  -2 reads_2.fq, --right reads_2.fq
                        Lecturas derechas para datos de RNA-seq emparejados (.fq, .fastq, .fq.gz, .fastq.gz)
  -s samples.tab, --sampleSheet samples.tab
                        Archivo de metadatos de muestras para análisis multi-muestra (delimitado por tabulaciones)
  -o optDNTRA_out, --outDir optDNTRA_out
                        Directorio de salida para resultados (predeterminado: optDNTRA_out)
  -r reference.fasta, --reference reference.fasta
                        Transcriptoma de referencia para comparación (.fa, .fasta)
  -se, --singleEnd      Establece los datos de entrada como lecturas de extremo simple (predeterminado: emparejadas)
  -ss {F,R,RF,FR}, --ss-lib-type {F,R,RF,FR}
                        Especificidad de la biblioteca de cadenas: F/R (extremo simple), RF/FR (emparejadas)
  --trim                Habilita el recorte de adaptadores y filtrado de calidad
  --qc                  Habilita informes de control de calidad para lecturas de entrada
  --buscoAsmt           Habilita la evaluación de completitud BUSCO
  --omarkAsmt           Habilita la evaluación de dominios proteicos OMArk
  --emapperAnno         Habilita la anotación funcional con eggNOG-mapper
  -v, --verbose         Habilita la salida de registro detallado
  -p THREADS, --threads THREADS
                        Número de hilos de CPU a usar (predeterminado: 1)
  --snakemakeOptions SNAKEMAKEOPTIONS
                        Opciones adicionales de Snakemake (por ejemplo, '--dryrun --rerun-incomplete')

¡Gracias por usar optDNTRA (Optimización de Ensamblaje de Transcriptoma RNA-seq De Novo)!
```

## Ejemplo de Comando

Para un escenario práctico de uso, considere el siguiente comando para ejecutar optDNTRA en lecturas emparejadas con recorte y control de calidad habilitados:

```bash
optDNTRA.py \
 --config defaults.yml \
 --transcript transcripts.fasta \
 --left left_reads.fq \
 --right right_reads.fq \
 --outDir optDNTRA_out \
 --trim \
 --qc \
 --threads 8
```

## Salida

Al completarse, `optDNTRA` genera varios archivos de salida en el directorio especificado. Los archivos de salida clave incluyen:

- `$outDir/results/02-optimization/03-transEvidence/transcript.flt.final.fa` - Ensamblajes de transcriptomas optimizados con secuencias de baja calidad o redundantes eliminadas, proporcionando un conjunto refinado de transcriptomas para análisis posteriores.

- `$outDir/results/02-optimization/03-transEvidence/transcript.flt.final.pep` - Archivo FASTA proteico derivado de ensamblajes de transcriptomas optimizados.

- `$outDir/results/03-assessment/Busco/` (si está habilitado) - Contiene puntuaciones de completitud del transcriptoma basadas en Ortologos Universales de Cópia Simple de Referencia.

- `$outDir/results/03-assessment/Omark/` (si está habilitado) - Contiene resultados de evaluación funcional.

- `$outDir/results/04-annotation/transAsm.emapper.annotations` (si está habilitado) - Anotaciones funcionales de eggNOG-mapper asignadas a transcriptomas.

Todos los archivos de salida están organizados en una carpeta de resultados estructurada, garantizando fácil acceso a métricas de control de calidad, transcriptomas optimizados y datos de evaluación para un mayor análisis o informe.

## Cita

Si utiliza optDNTRA en su investigación, por favor cite:

- Xue Hao-Chen, Xu Zhou-Geng, Liu Yu-Jie & Wang Jia-Wei. (2025). A unified cell atlas of vascular plants reveals cell-type foundational genes and accelerates gene discovery. Cell. DOI: [10.1016/j.cell.2025.07.036](https://doi.org/10.1016/j.cell.2025.07.036)
