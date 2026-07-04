# Variant Calling e Análise de Resistência em *Mycobacterium leprae*
### Pipeline de identificação de SNPs a partir de material clínico direto por sequenciamento Oxford Nanopore (ONT)
 
---
 
## Visão Geral
 
Este projeto implementa um pipeline bioinformático para identificação, filtragem e anotação de variantes genéticas em *Mycobacterium leprae* — o agente etiológico da hanseníase — a partir de amostras clínicas sequenciadas por nanopore (ONT). O foco principal é a detecção de mutações missense no gene **folP1** (dihidropteroato sintase), associadas à resistência à dapsona, com suporte à investigação de outros genes de resistência a drogas (rpoB, gyrA, gyrB, folP2 e 23S).
 
O pipeline foi desenvolvido considerando as limitações intrínsecas do material biológico: *M. leprae* não pode ser cultivada em meios artificiais, portanto, o sequenciamento é realizado diretamente a partir de amostras do paciente, resultando em proporções variáveis de DNA bacteriano em background de DNA do hospedeiro humano. Todos os thresholds de filtragem foram ajustados para esse cenário.

## Estrutura do Repositório
 
```
project/
├── scripts/
│        ├── QC_MLeprae.sh         # Etapa 1: QC e filtragem de reads
│        ├── report_MLeprae.sh     # Etapa 2: Gráficos de relatório
│        ├── Alig_MLeprae.sh       # Etapa 3: Alinhamento das reads no genoma NC_002677.1
│        ├── VariantC_MLeprae.sh   # Etapa 4: Chamada de variantes 
│        └── Ann_MLeprae.sh        # Etapa 5: Filtragem VCF e anotação funcional
├── data/
│        ├── clair3_models/
│        │    └── ont_pytorch/      # Modelo Clair3 v2 (PyTorch)
│        │       ├── pileup.pt
│        │       └── full_alignment.pt
│        └── ref/                      
│             ├── Mycobacterium_leprae_TN.fasta   # Genoma de referência (NC_002677.1)
│             ├── amplicons.bed                   # Coordenadas dos amplicons
│             ├── primers.bed                     # Coordenadas dos primers
│             └── rename_map.txt                  # Mapa de renomeação de cromossomo para snpEff
├── results/
│        ├── processed_reads/       # Reads após QC (gerado automaticamente)
│        ├── report_reads/          # Gráficos png da qualidade das amostras (gerados automaticamente)
│        ├── alignment_data/        # Arquivos .bam e índices (gerados automaticamente)
│        ├── VC_results/            # VCFs por amostra (gerado automaticamente)
│        │    └── aln_XXXX/
│        │         ├── merge_output.vcf.gz         # VCF final do Clair3 (usado para anotação)
│        │         ├── pileup.vcf.gz               # VCF do modelo pileup (intermediário)
│        │         └── full_alignment.vcf.gz       # VCF do modelo full-alignment (intermediário)
│        └── annotation_results/          # Resultados de anotação (gerados automaticamente)
│             └── aln_XXXX/
│                  ├── aln_XXXX_filtered.vcf.gz          # VCF filtrado
│                  ├── aln_XXXX_annotated.vcf            # VCF anotado pelo snpEff
│                  ├── aln_XXXX_variants.tsv             # Todas as variantes anotadas
│                  ├── aln_XXXX_folP1_missense.tsv       # Apenas missense em folP1
│                  └── aln_XXXX_variants_1letter.tsv     # Todas as variantes (notação 1 letra)
└── snpeff/

```
 
---
## Dependências
 
Todas as ferramentas devem ser instaladas via Mamba em environments Conda separados.
 
### Environment `clair3_v2` (variant calling)
 
```bash
mamba create -n clair3_v2 \
  -c conda-forge -c bioconda \
  python=3.11 clair3 samtools bedtools bcftools \
  filtlong porechop minimap2 snpeff \
  -y
```
 
| Ferramenta | Versão testada | Função |
|---|---|---|
| filtlong | ≥0.2.1 | Filtragem de reads por tamanho e qualidade |
| porechop | ≥0.2.4 | Remoção de adaptadores ONT |
| minimap2 | ≥2.26 | Alinhamento long-read |
| samtools | ≥1.18 | Manipulação de BAM |
| bedtools | ≥2.31 | Cálculo de cobertura por amplicon |
| Clair3 | 2.0.1 | Variant calling (deep learning, PyTorch) |
| bcftools | ≥1.18 | Filtragem de VCF |
| snpEff | 5.4c | Anotação funcional de variantes |
| SnpSift | 5.4c | Extração de campos do VCF anotado |
 
### Modelo Clair3
 
```bash
mkdir -p clair3_models/ont_pytorch
wget https://www.bio8.cs.hku.hk/clair3/clair3_models_pytorch/ont/full_alignment.pt \
  -P clair3_models/ont_pytorch/
wget https://www.bio8.cs.hku.hk/clair3/clair3_models_pytorch/ont/pileup.pt \
  -P clair3_models/ont_pytorch/
```
 
### Banco de dados snpEff
 
```bash
snpEff download Mycobacterium_leprae_tn
```
 
---
 ## Genes de Resistência Monitorados
 
| Gene | Proteína | Droga | Mecanismo |
|---|---|---|---|
| folP1 | Dihidropteroato sintase (DHPS) | Dapsona | Mutações nos códons 53 e 55 |
| rpoB | RNA polimerase subunidade β | Rifampicina | Mutações na RRDR |
| gyrA | DNA girase subunidade A | Fluoroquinolonas | Mutações na QRDR |
| gyrB | DNA girase subunidade B | Fluoroquinolonas | Mutações na QRDR |
| folP2 | Dihidropteroato sintase 2 | Dapsona | Papel ainda em investigação |
| 23S rRNA | RNA ribossomal 23S | Macrolídeos | Mutações no domínio V |
 
---

## Contato
 
Desenvolvido no Laboratório de Genética Humana e Médica (LGHM). 
Universidade Federal do Pará (UFPA) — Belém, Pará, Brasil.
