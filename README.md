# Taxonomic-profiling-Resistance-detection-and-Analysis-of-Microbial-functional-Activity


Protocol per analitzar les dades obtingudes per whole genome sequencing. 
Per limitacions pressupostaries partim d'un output de 2gb per mostra. 



# Filtratge

Iniciem el procés analitzant els reads amb FastQC:

```
sudo apt-get update
sudo apt-get -y install fastqc
```

Obrim FastQC desde la terminal de linux:

```
fastqc
```

Carreguem els reads que volguem analitzar. Principalment ens hem de fixar en l'apartat "Per base sequence content", ja que ens indica quina part del read correspon als adaptadors/primers. També cal fixar-se en l'apartat "Per base sequence quality" ja que ens dirà si cap al final de la seqüenciació del read es van introduïr més errors dels assumibles. 

Per eliminar aquelles regions amb adaptadors/primers o de mala qualitat utilitzarem cutadapt amb conda (o miniconda, depén del que s'estigui utilitzant). Idealment crearem un ambient especial per a aquest programa i així evitarem interaccions entre diferents programes que utilitzarem amb conda:

```
conda create -n cutadaptenv cutadapt
```

Per activar l'ambient només cal escriure aquesta ordre i llavors ja podrem executar el programa:

```
conda activate cutadaptenv
```

La part esquerra de la terminal canvia, indicant-nos que ara estem en l'ambient indicat

Per marxar dels ambients només cal escriure: 

```
conda deactivate
```

Un cop en l'ambient de cutadapt de conda, utilitzem el següent codi per tallar les regions que no ens interessen. L'argument cores=0 indica que utilitzi tota la cpu disponible. En cas de no voler-ho, modular el valor d'acord amb les cpu's disponibles. Per retallar bases de l'extrem 3', cal posar el valor de bases en negatiu. Per exemple, si d'un fragment de 300 pb volem tallar a partir de la 270, caldrà posar -30. Cal tenir en compte la llargada dels fragments quan fem talls successius, no utilitzar el tamany original per fer els càlculs. També es pot tallar per qualitat amb l'argument -q 30, que eliminarà la part del read que no passi el valor q. 

```
cutadapt -u NUMERO_DE_BASES -o NOM_ARXIU_OUTPUT.fastq.gz NOM_ARXIU_INPUT.fastq.gz --cores=0
```

Si treballem amb un alt número de mostres potser ens convé utilitzar un script en shell. Per exemple, aquest script ens permetria aplicar l'ordre de cutadapt a tots els arxius amb extensió .fastq.gz presents en la carpeta on s'executi l'script. En aquest cas es va optar per tallar 15 nucleòtids de l'extrem 5' i res de l'extrem 3'. 

```
var="trimmed"
for file in *.fastq.gz; do 
    cutadapt -u 15 -o $var$file $file --cores=0
done 
```
És important donar permisos d'execució amb chmod +x a l'script, o no s'executarà. 
Per executar l'script només cal estar en la carpeta on estaran els arxius, tenir l'ambient de conda activat i escriure:

```
./NOM_SCRIPT.sh
```


# Metaphlan

A partir d'aquí ja tenim, si no hi ha cap problema en la qualitat dels reads, els arxius preparats per fer els anàlisis. Comencem fent l'anàlisi de la diversitat microbiana utilitzant MetaPhlAn 4.0.

L'instal·lem amb conda, igual que el cutadapt (aqui també instal·les algunes cosetes extra):

```
conda create --name metaphlan_env 
conda install -c conda-forge bioconda metaphlan
```

A més, hem d'instal·lar la base de dades de MetaPhlAn. Son 11gb o sigui que triga una estona:

```
metaphlan --install 
```

Els estudis amb MetaPhlAn solen incloure l'estudi de diverses mostres. Donat que el temps d'execució per mostra és prou llarg, val la pena fer un script de shell tal i com hem fet amb cutadapt. Els arguments no tenen cap secret, la gràcia principal està en la creació de noms que ens siguin adequats en fases posteriors de l'anàlisis. 

```
prova1="_1.fastq.gz"
prova2="_2.fastq.gz"
prova3="_profile.txt"
for file in *_1.fastq.gz; do
	metaphlan "${file/_1.fastq.gz/"$prova1"},${file/_1.fastq.gz/"$prova2"}" --bowtie2out "output_metaphlan/${file/_1.fastq.gz/"$prova3"}.bowtie2.bz2" --nproc 110 --input_type fastq -o "output_metaphlan/${file/_1.fastq.gz/"$prova3"}.txt"
done
```

MetaPhlAn és incapaç de generar un sol arxiu encara que li diguis que totes les mostres van juntes, però si que et permet juntar totes les taules (els arxius .txt) a posteriori. Per fer això utilitzem aquesta línia de codi:

```
merge_metaphlan_tables.py *_profile.txt > merged_abundance_table.txt
```

L'output de MetaPhlAn consisteix en resultats jeràrquics d'acord a la taxonomia bacteriana:

Aquesta informació és molt útil però és difícil treballar-hi si volem fer anàlisis fora del pipeline de MetaPhlAn. Per tant, ja sigui utilitzant filtre de Calc, Excel, R, o utilitzant el codi que el tutorial de MetaPhlAn proporciona (compte almb els seds, cal adequar-los al metadata de les mostres propies):

```
grep -E "s__|clade" merged_abundance_table.txt \
| grep -v "t__" \
| sed "s/^.*|//g" \
| sed "s/clade_name/body_site/g" \
| sed "s/SRS[0-9]*-//g" \
> merged_abundance_table_species.txt
```

El codi amb R seria:

```
taula_junts <- read.table("RUTA_TAULA", sep = "\t")

taula_junts_spp <- subset(taula_junts, grepl("s__", taula_junts$V1) == TRUE)
taula_junts_spp <- subset(taula_junts_spp, grepl("t__", taula_junts_spp$V1) == FALSE)

str(taula_junts_spp)

for(i in 2:ncol(taula_junts_spp)){
  taula_junts_spp[,i] <- as.numeric(taula_junts_spp[,i])
}
colnames(taula_junts_spp) <- c(taula_junts[1,])
rownames(taula_junts_spp) <- c(1:nrow(taula_junts_spp))

noms <- data.frame(strsplit(taula_junts_spp$clade_name, split = "s__"))
noms <- noms[2,]
noms <- t(noms)
rownames(noms) <- 1:nrow(noms)
taula_junts_spp$clade_name <- c(noms)
```


El cas és que podem arribar a una taula amb les freqüencies relatives de cada espècie (o rang taxonòmic triat) per mostra. Per comprovar-ho, recordar que la suma de tots els valors per mostra ha de ser 100. El resultat pot quedar algo similar a:

A partir d'aqui podem realitzar diferents anàlisis estadístics amb R. Per altra banda, també podem utilitzar algunes funciones pròpies de MetaPhlAn per generar gràfics interessants:


## Anàlisis en R

### Barplots

Per fer barplots de les mitges de les especies bacterianes podem fer servir aquest codi (els números de columnes dependran de com estiguin organitzades les mostres en el data.frame):

```
taula_junts_belgium <- taula_junts_spp[,c(1,2:15)]
taula_behe <- taula_junts_belgium[,c(1,2:8)]
taula_bepe <- taula_junts_belgium[,c(1,9:15)]
taula_junts_chile <- taula_junts_spp[,c(1,16:29)]
taula_clhe <- taula_junts_chile[,c(1,2:8)]
taula_clpe <- taula_junts_chile[,c(1,9:15)]
taula_junts_spain <- taula_junts_spp[,c(1,30:43)]
taula_eshe <- taula_junts_spain[,c(1,2:8)]
taula_espe <- taula_junts_spain[,c(1,9:15)]
taula_junts_healthy <- taula_junts_spp[,c(1,2:8,16:22,30:36)]
taula_junts_perio <- taula_junts_spp[,c(1,9:15,23:29,37:43)]
```

Amb aquest codi podem mirar grups concrets (en aquest cas Bèlgica separant per diagnòstic i que tinguin com a mínim un 1% d'abundància relativa):

```
mitges_behe <- c()
sd_behe <- c()
for(i in 1:nrow(taula_behe)){
  mitges_behe[i] <- mean(unlist(c(taula_behe[i,c(2:8)])))
  sd_behe[i] <- sd(unlist(c(taula_behe[i,c(2:8)])))
}
barplot_behe <- data.frame(Taxa = taula_behe$clade_name, Mean = mitges_behe, SD = sd_behe)

mitges_bepe <- c()
sd_bepe <- c()
for(i in 1:nrow(taula_bepe)){
  mitges_bepe[i] <- mean(unlist(c(taula_bepe[i,c(2:8)])))
  sd_bepe[i] <- sd(unlist(c(taula_bepe[i,c(2:8)])))
}
barplot_bepe <- data.frame(Taxa = taula_bepe$clade_name, Mean = mitges_bepe, SD = sd_bepe)

barplot_belgium <- bind_rows(barplot_behe[1:nrow(barplot_behe),], barplot_bepe[1:nrow(barplot_bepe),]) 
barplot_belgium <- data.frame(barplot_belgium, Diagnosis = c(rep("Healthy", length(mitges_behe)), rep("Periodontitis", length(mitges_bepe))))
barplot_belgium <- barplot_belgium[barplot_belgium$Mean > 1,]

ggplot(data=barplot_belgium, aes(x=Taxa, y=Mean, fill=Diagnosis)) +
  geom_bar(stat="identity") +
  scale_fill_brewer(palette="Paired") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
```

Si volem veure tots els grups en un sol gràfic:

```
mitges_behe <- c()
sd_behe <- c()
for(i in 1:nrow(taula_behe)){
  mitges_behe[i] <- mean(unlist(c(taula_behe[i,c(2:8)])))
  sd_behe[i] <- sd(unlist(c(taula_behe[i,c(2:8)])))
}
barplot_behe <- data.frame(Taxa = taula_behe$clade_name, Mean = mitges_behe, SD = sd_behe)

mitges_bepe <- c()
sd_bepe <- c()
for(i in 1:nrow(taula_bepe)){
  mitges_bepe[i] <- mean(unlist(c(taula_bepe[i,c(2:8)])))
  sd_bepe[i] <- sd(unlist(c(taula_bepe[i,c(2:8)])))
}
barplot_bepe <- data.frame(Taxa = taula_bepe$clade_name, Mean = mitges_bepe, SD = sd_bepe)

mitges_clhe <- c()
sd_clhe <- c()
for(i in 1:nrow(taula_clhe)){
  mitges_clhe[i] <- mean(unlist(c(taula_clhe[i,c(2:8)])))
  sd_clhe[i] <- sd(unlist(c(taula_clhe[i,c(2:8)])))
}
barplot_clhe <- data.frame(Taxa = taula_clhe$clade_name, Mean = mitges_clhe, SD = sd_clhe)

mitges_clpe <- c()
sd_clpe <- c()
for(i in 1:nrow(taula_clpe)){
  mitges_clpe[i] <- mean(unlist(c(taula_clpe[i,c(2:8)])))
  sd_clpe[i] <- sd(unlist(c(taula_clpe[i,c(2:8)])))
}
barplot_clpe <- data.frame(Taxa = taula_clpe$clade_name, Mean = mitges_clpe, SD = sd_clpe)

mitges_eshe <- c()
sd_eshe <- c()
for(i in 1:nrow(taula_eshe)){
  mitges_eshe[i] <- mean(unlist(c(taula_eshe[i,c(2:8)])))
  sd_eshe[i] <- sd(unlist(c(taula_eshe[i,c(2:8)])))
}
barplot_eshe <- data.frame(Taxa = taula_eshe$clade_name, Mean = mitges_eshe, SD = sd_eshe)

mitges_espe <- c()
sd_espe <- c()
for(i in 1:nrow(taula_espe)){
  mitges_espe[i] <- mean(unlist(c(taula_espe[i,c(2:8)])))
  sd_espe[i] <- sd(unlist(c(taula_espe[i,c(2:8)])))
}
barplot_espe <- data.frame(Taxa = taula_espe$clade_name, Mean = mitges_espe, SD = sd_espe)

barplot_global <- bind_rows(barplot_behe[1:nrow(barplot_behe),], barplot_bepe[1:nrow(barplot_bepe),], barplot_clhe[1:nrow(barplot_clhe),], barplot_clpe[1:nrow(barplot_clpe),], barplot_eshe[1:nrow(barplot_eshe),], barplot_espe[1:nrow(barplot_espe),]) 
barplot_global <- data.frame(barplot_global, Diagnosis = c(rep("Belgium Healthy", length(mitges_behe)), rep("Belgium Periodontitis", length(mitges_bepe)), rep("Chile Healthy", length(mitges_clhe)), rep("Chile Periodontitis", length(mitges_clpe)), rep("Spain Healthy", length(mitges_eshe)), rep("Spain Periodontitis", length(mitges_espe))))
barplot_global <- barplot_global[barplot_global$Mean > 1,]

ggplot(data=barplot_global, aes(x=Taxa, y=Mean, fill=Diagnosis)) +
  geom_bar(stat="identity") +
  scale_fill_brewer(palette="Paired") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
```

### Gràfics d'ordenació

Preparem la taula de resultats a nivell d'espècie que hem fet abans a un format més còmode canviant el nom de les columnes. També deixem preparat un metadata ràpid (si hi ha moltes variables surt més a compte importar-lo directament).

```
taula_global <- taula_junts_spp
noms_columnes <- gsub("_bowtie_file", "", c(colnames(taula_global)))
colnames(taula_global) <- noms_columnes

metadata <- data.frame(Sample = c(colnames(taula_global[-1])), Country = c(rep("Belgium", 14), rep("Chile", 14), rep("Spain", 14)), Diagnose = c(rep("Healthy", 7), rep("Periodontitis", 7), rep("Healthy", 7), rep("Periodontitis", 7), rep("Healthy", 7), rep("Periodontitis", 7)))

taula_global2 <- cbind(Taxa = taula_global[,1], taula_global[,2:ncol(taula_global)]/100)
```

Per analitzar amb vegan ens cal tenir les dades en una matriu amb la taxonomia a les columnes i les mostres a les files, per tant ho transposem: 

```
taula_global_mat <- taula_global2 |> 
  column_to_rownames("Taxa") |> 
  as.matrix() |>
  t()
```

Comencem graficant les dades amb gràfic PCoA amb distància Bray-Curtis, on cada punt és una mostra:

```
dist_mat <- vegdist(taula_global_mat)

cmd_res <- cmdscale(dist_mat, 
                   k = (nrow(taula_global_mat) - 1),
                   eig = TRUE)

pcoa_df = tibble(PC1 = cmd_res$points[,1], 
                 PC2 = cmd_res$points[,2])

ggplot(pcoa_df, aes(x = PC1, y = PC2)) + 
  geom_point(size = 3)
```

Podem colorejar els punts segons les variables que estiguem estudiant com poden ser el diagnòstic:

```
pcoa_meta <- bind_cols(pcoa_df, metadata)

ggplot(pcoa_meta,
       aes(x = PC1, y = PC2, color = Diagnosis)) + 
  geom_point(size = 3) 

```

O el pais:

```
ggplot(pcoa_meta,
       aes(x = PC1, y = PC2, color = Country)) + 
  geom_point(size = 3) 
```

O les dues: 

```
ggplot(pcoa_meta, aes(x = PC1, y = PC2)) + 
  geom_point(aes(shape = Diagnosis, color = Country), size = 3)
```

Podem fer gràfics on, per exemple, s'incloguin la posició en la que certes especies son més rellevants:

```
wa_data <- wascores(cmd_res$points[,1:2], taula_global_mat) |>
  as_tibble(rownames = 'species')

species_list <- c("Actinomyces_oris", "Bacteroidetes_oral_taxon_274", "Corynebacterium_matruchotii", "Filifactor_alocis", "Porphyromonas_endodontalis", "Porphyromonas_gingivalis", "Prevotella_oris", "Rothia_dentocariosa", "Streptococcus_gordonii", "Streptococcus_mitis", "Streptococcus_oralis", "Tannerella_forsythia", "Treponema_denticola", "Veillonella_parvula")

wa_species_subset <- wa_data |> 
  filter(species %in% species_list)

p <- ggplot(pcoa_meta, aes(x = PC1, y = PC2)) + 
  geom_point(aes(shape = Diagnosis, color = Country), size = 3) 

p_species <- p +  
  geom_text(data = wa_species_subset,
            aes(x = V1, y = V2, 
                label = species), 
            color = "black", 
            size = 3)
```

### Càlculs diversitat alpha i beta

Passem les dades a un objecte phyloseq ajustant el format de MetaPhlAn al de phyloseq:

```
taula_otus_metaphlan <- taula_global_mat

tax_table_metaphlan <- data.frame(Kingdom = c(rep("Bacteria_k", length(colnames(taula_otus_metaphlan)))), Phylum = c(rep("Bacteria_p", length(colnames(taula_otus_metaphlan)))), Class = c(rep("Bacteria_c", length(colnames(taula_otus_metaphlan)))), Order = c(rep("Bacteria_o", length(colnames(taula_otus_metaphlan)))), Family = c(rep("Bacteria_f", length(colnames(taula_otus_metaphlan)))), Genus = c(rep("Bacteria_g", length(colnames(taula_otus_metaphlan)))), Species = c(colnames(taula_otus_metaphlan)))

rownames(tax_table_metaphlan) <- c(colnames(taula_otus_metaphlan))

samdf_metaphlan <- metadata 
rownames(samdf_metaphlan) <- c(samdf_metaphlan$Sample)

library(phyloseq)

ps_metaphlan <- phyloseq(otu_table(round(taula_otus_metaphlan*100), taxa_are_rows = FALSE), tax_table(tax_table_metaphlan), sample_data(samdf_metaphlan))
```

S'ha de tenir en compte que MetaPhlAn ens entrega les dades en format d'abundància relativa i que per tant hem d'anar en compte a l'hora d'estimar la diversitat alpha i beta.

En quant a la diversitat alpha, podem utilitzar observed i shannon:

```
box_diagnosis_observed <- plot_richness(ps_metaphlan, "Diagnosis", measures=c("Observed"), color = NULL)
shannon_observed <- data.frame(box_diagnosis_observed$data)
ggplot(shannon_observed, aes(y = value, x = Diagnosis)) +
  geom_boxplot(size = 0.8, aes(x=Diagnosis), color = "black", fill = c("white", "grey", "white", "grey", "white", "grey")) +
  facet_wrap(~ Country, nrow = 1) +
  ggtitle("Observed") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), axis.line = element_line(colour = "black"),
        legend.position = "none", plot.title = element_text(hjust = 0.5), strip.text = element_text(size = 11),
        axis.text = element_text(size=10), axis.title = element_text(size=10), text = element_text(size=10), 
        axis.text.x = (element_text(angle = 90, vjust = 0.5, hjust = 0.5)), axis.title.x = element_blank(),
        strip.background = element_rect(color= "black", fill="white", size = 1)) +
  ylab("Alpha Diversity Measure") +
  scale_color_hue(direction = -1)
```

```
box_diagnosis_shannon <- plot_richness(ps_metaphlan, "Diagnosis", measures=c("Shannon"), color = NULL)
shannon_diagnosis <- data.frame(box_diagnosis_shannon$data)
ggplot(shannon_diagnosis, aes(y = value, x = Diagnosis)) +
  geom_boxplot(size = 0.8, aes(x=Diagnosis), color = "black", fill = c("white", "grey", "white", "grey", "white", "grey")) +
  facet_wrap(~ Country, nrow = 1) +
  ggtitle("Shannon Index") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        panel.background = element_blank(), axis.line = element_line(colour = "black"),
        legend.position = "none", plot.title = element_text(hjust = 0.5), strip.text = element_text(size = 11),
        axis.text = element_text(size=10), axis.title = element_text(size=10), text = element_text(size=10), 
        axis.text.x = (element_text(angle = 90, vjust = 0.5, hjust = 0.5)), axis.title.x = element_blank(),
        strip.background = element_rect(color= "black", fill="white", size = 1)) +
  ylab("Alpha Diversity Measure") +
  scale_color_hue(direction = -1)
```

Per analitzar si hi ha diferències entre grups, primer creem la taula amb els indicadors i la fusionem amb el metadata:

```
alpha_diversity_ps_metaphlan <- estimate_richness(ps_metaphlan, split = TRUE, measures = NULL)
taula_diversitat <- data.frame(alpha_diversity_ps_metaphlan, samdf_metaphlan)
```

Mirem la normalitat i la homocedasticitat de les dades per veure quins tests estadístics aplicar:

```
shapiro.test(taula_diversitat$Observed)
shapiro.test(taula_diversitat$Shannon)
```

En els dos casos veiem que no podem rebutjar la hipòtesi nula, de manera que acceptem que presenten una distribució normal.

```
fligner.test(taula_diversitat$Observed, taula_diversitat$Country)
fligner.test(taula_diversitat$Observed, taula_diversitat$Diagnosis)
fligner.test(taula_diversitat$Observed, taula_diversitat$Country_Diagnosis)
```

```
fligner.test(taula_diversitat$Shannon, taula_diversitat$Country)
fligner.test(taula_diversitat$Shannon, taula_diversitat$Diagnosis)
fligner.test(taula_diversitat$Shannon, taula_diversitat$Country_Diagnosis)
```

En cap dels casos rebutgem l'hipòtesi nula, de manera que, en aquest anàlisi particular, podem dur a terme tests estadístics paramètrics. En aquest cas farem anova:

```
summary(aov(taula_diversitat$Observed ~ taula_diversitat$Diagnosis))
summary(aov(taula_diversitat$Observed ~ taula_diversitat$Country))
summary(aov(taula_diversitat$Observed ~ taula_diversitat$Country_Diagnosis))
```

Veiem que no hi ha resultats significatius amb l'Anova i per tant no caldria fer cap anàlisi posterior. Tot i això, deixo el codi que faria falta a continuació per si fos necessari:

```
TukeyHSD(aov(taula_diversitat$Observed ~ taula_diversitat$Country_Diagnosis), conf.level = .95)
```

Per calcular si hi ha diferencies en quant a la beta diversitat, preparem la informació i apliquem adonis. Primer hem de comprovar la homogeneitat de la variança (en cas de que hi hagi heterogeneitat no es pot aplicar PERMANOVA):

```
library("vegan")
beta_diversity_metaphlan <- phyloseq::distance(ps_metaphlan, "bray")
anova(vegan::betadisper(beta_diversity_metaphlan, taula_diversitat$Diagnosis))
```

Veiem que hi ha homogeneitat de la variança i per tant podem aplicar PERMUTEST amb la funció adonis2:

```
adonis2(beta_diversity_metaphlan ~ taula_diversitat$Diagnosis)
```

Tal i com veiem als gràfics d'ordenació, el diagnòstic permet explicar la composició microbiana en les mostres que estem treballant. Si analitzem la variable "Country", la qual donava lloc a una menor clusterització al gràfic, veiem com aquesta variable no és capaç d'explicar la composició microbiana de manera significativa:

```
anova(vegan::betadisper(beta_diversity_metaphlan, taula_diversitat$Country))
adonis2(beta_diversity_metaphlan ~ taula_diversitat$Country)
```

### Càlculs d'abundancia diferencial

Per analitzar si certs gèneres presentn abundancia diferencial segons les variables que estiguem estudiant, l'equip de MetaPhlAn i HUMAnN recomanen MaAsLin2, que basa el seu anàlisi en la generació de models lineals.

MaAsLin2 vol les mostres en files i les variables en columnes. També volem tots els ítems en númeric (per assegurar-ho apliquem la funció del següent chunk)

```
taula_global_transposed <- data.frame(t(taula_global))
colnames(taula_global_transposed) <- c(taula_global_transposed[1,])
taula_global_transposed <- taula_global_transposed[-1,]
taula_global_transposed <- mutate_all(taula_global_transposed, function(x) as.numeric(as.character(x)))

taula_metadata_maaslin <- taula_diversitat[,-c(1:10)]
```

Executem la funció de MaAsLin2. A "fixed_effects" triem la o les variables que volguem analitzar. Adicionalment, en el cas de que les variables tinguin més de 2 nivells, cal afegir l'argument "reference = c(X,Y)", on X és la variable referencia i Y el nivell de referencia dintre de la variable. En aquest exemple només tenim 2 nivells a la variable "Diagnosis" i per tant no cal afegir-ho.

```
library("Maaslin2")
fit_data <- Maaslin2(input_data = df2, 
                     input_metadata = taula_metadata_maaslin, 
                     output = "OUTPUT_maaslin", 
                     normalization = "NONE", 
                     fixed_effects = "Diagnosis")
```

Els resultats de MaAsLin2 es creen en la carpeta que li indiquem, a part de l'objecte en l'ambient R. En la carpeta es generen uns boxplots que poden resultar útils. En tot cas, també es pot transformar els valors de coefficients en L2FC i quedar-se amb els p-valors ajustats creant una taula amb el següent codi:

```
fit_data$results[,4]
fc<- exp(fit_data$results[,4]) 
L2FC <- log2(fc) 
taula_res_maaslin <- data.frame(fit_data$results[,c(1:3,6)], L2FC)
```

# AMRfinder plus

AMRfinder plus ens permet trobar gens de resistencia a antibiòtics a partir de reads obtinguts per WGS. Aquests reads poden provenir tant de mostres que continguin diversos genomes, com d'un sol microorganisme. AMRfinder plus requereix contigs per treballar, de manera que comencem l'anàlisi utilitzant el programa MEGAHIT. 

De nou, l'instal·lem en un ambient aïllat de conda:

```
conda create --name megahitenv
conda activate megahitenv
conda install -c bioconda megahit
```

Per executar diverses mostres amb una sola ordre tornem a fer un script de shell:

```
prova1="_1.fastq.gz"
prova2="_2.fastq.gz"
for file in *_1.fastq.gz; do
	megahit -1 "${file/_1.fastq.gz/"$prova1"}" -2 "${file/_1.fastq.gz/"$prova2"}" -o "megahit/${file/_1.fastq.gz/""}"
done
```

L'estructura d'arxius que ens retorna MEGAHIT no és la més adient per després utilitzar AMRfinder plus. Per tant, podem utilitzar un altre script per extreure els arxius que ens interessen (final.contigs.fa) de cada mostra, afegir-li un identificador i deixar-los preparats a una carpeta per llavors utilitzar ARMfinder plus:

```
arxiu="final.contigs.fa"
output="output/"
for file in */; do
	cp $file$arxiu $output"${file/'/'/".fa"}"
done
```

La instal·lació d'ARMfinder plus:

```

conda create --name armfinderenv
conda activate armfinderenv
conda install -c bioconda -c conda-forge ncbi-amrfinderplus
```

Ara analitzem el contingut de totes les mostres amb aquest script:

```
arxiu="final.contigs.fa"
report="reportarmfinder.txt"
for file in */; do
	amrfinder -n $file$arxiu --threads 100 -o "${file/'/'/"_$report"}"
done
```

El resultats d'ARMfinder plus no van lligats a microorganismes si es tracta d'una mostra no exènica. Si que ens indica, però, a quin contig ha trobat els gens i quins %s de cobertura i identitat hi ha. Per exemple, en aquesta mostra es van poder identificar 3 gens de resistencia:

Si treballem amb suficients mostres podem fer un anàlisi estadístic sobre com es reparteixen les resistencies a antibiòtics. Tot i així cal anar amb compte. La profunditat de la seqüenciació afecta seriosament la validesa d'aquest resultat. Per tant, amb outputs baixos seria millor, o més prudent, limitar-nos a un anàlisi de prevalença.

L'anàlisi el fem agrupant totes les taules resultants i analitzem amb Chi o Fisher (depenent dels resultats i després fent proves aparellades tal i com es veu en el codi següent). El "print" del codi està únicament per veure els resultats en pantalla a RStudio. 

```

library("rlist")
library("stringr")
library("ggplot2")
library("ggstatsplot")
library("installr")
library("rstatix")

llista_arxius <- list.files("C:/Users/alex.arredondo/OneDrive - DENTAID/Documents/wgs_armfinder/")
ID <- str_split_i(llista_arxius[-57], "_", 1)
path <- c("C:/Users/alex.arredondo/OneDrive - DENTAID/Documents/wgs_armfinder/")

funcio_tauletes <- function(directori){
  data.frame(read.delim2(paste(path, directori, sep = ""), header = TRUE, sep = "\t"))
}

agrupades <- lapply(llista_arxius[-57], funcio_tauletes)
agrupades_df <- list.rbind(agrupades)

n_files_agrupades <- c()
for(i in 1:length(agrupades)){
  n_files_agrupades[i] <- nrow(agrupades[[i]])
}

noms_mostres <- c(rep(ID, n_files_agrupades))

agrupades_df <- cbind(agrupades_df, noms_mostres)

pais <- c()
diagnostic <- c()
for(i in 1:nrow(agrupades_df)){
  if(str_detect(agrupades_df$noms_mostres[i], "BE") == TRUE){
    pais[i] <- "Belgium"
  }
  if(str_detect(agrupades_df$noms_mostres[i], "ES") == TRUE){
    pais[i] <- "Spain"
  }
  if(str_detect(agrupades_df$noms_mostres[i], "CL") == TRUE){
    pais[i] <- "Chile"
  }
  if(str_detect(agrupades_df$noms_mostres[i], "^PE") == TRUE){
    pais[i] <- "Peru"
  }
  if(str_detect(agrupades_df$noms_mostres[i], "HE") == TRUE){
    diagnostic[i] <- "Healthy"
  }
  if(str_detect(agrupades_df$noms_mostres[i], "ESPE") == TRUE){
    diagnostic[i] <- "Periodontitis"
  }
  if(str_detect(agrupades_df$noms_mostres[i], "BEPE") == TRUE){
    diagnostic[i] <- "Periodontitis"
  }
  if(str_detect(agrupades_df$noms_mostres[i], "PEPE") == TRUE){
    diagnostic[i] <- "Periodontitis"
  }
  if(str_detect(agrupades_df$noms_mostres[i], "CLPE") == TRUE){
    diagnostic[i] <- "Periodontitis"
  }
}

agrupades_df <- cbind(agrupades_df, pais, diagnostic)

test <- fisher.test(table(agrupades_df$Gene.symbol, agrupades_df$diagnostic), workspace = 2e8)
print(pairwise_fisher_test(table(agrupades_df$Gene.symbol, agrupades_df$diagnostic), p.adjust.method = "holm", detailed = FALSE), n = 300)

test2 <- fisher.test(table(agrupades_df$Gene.symbol, agrupades_df$pais), workspace = 2e8)
print(pairwise_fisher_test(table(agrupades_df$Gene.symbol[agrupades_df$pais == "Belgium" | agrupades_df$pais == "Spain"], 
                                 agrupades_df$pais[agrupades_df$pais == "Belgium" | agrupades_df$pais == "Spain"]), 
                           p.adjust.method = "holm", detailed = FALSE), n = 300)

print(pairwise_fisher_test(table(agrupades_df$Gene.symbol[agrupades_df$pais == "Belgium" | agrupades_df$pais == "Peru"], 
                                 agrupades_df$pais[agrupades_df$pais == "Belgium" | agrupades_df$pais == "Peru"]), 
                           p.adjust.method = "holm", detailed = FALSE), n = 300)

print(pairwise_fisher_test(table(agrupades_df$Gene.symbol[agrupades_df$pais == "Belgium" | agrupades_df$pais == "Chile"], 
                                 agrupades_df$pais[agrupades_df$pais == "Belgium" | agrupades_df$pais == "Chile"]), 
                           p.adjust.method = "holm", detailed = FALSE), n = 300)

print(pairwise_fisher_test(table(agrupades_df$Gene.symbol[agrupades_df$pais == "Spain" | agrupades_df$pais == "Peru"], 
                                 agrupades_df$pais[agrupades_df$pais == "Spain" | agrupades_df$pais == "Peru"]), 
                           p.adjust.method = "holm", detailed = FALSE), n = 300)

print(pairwise_fisher_test(table(agrupades_df$Gene.symbol[agrupades_df$pais == "Spain" | agrupades_df$pais == "Chile"], 
                                 agrupades_df$pais[agrupades_df$pais == "Spain" | agrupades_df$pais == "Chile"]), 
                           p.adjust.method = "holm", detailed = FALSE), n = 300)

print(pairwise_fisher_test(table(agrupades_df$Gene.symbol[agrupades_df$pais == "Peru" | agrupades_df$pais == "Chile"], 
                                 agrupades_df$pais[agrupades_df$pais == "Peru" | agrupades_df$pais == "Chile"]), 
                           p.adjust.method = "holm", detailed = FALSE), n = 300)

```

Les taules de freqüència les podem graficar fàcilment:

```{r}
ggplot(agrupades_df) +
  aes(x = Gene.symbol, fill = diagnostic) +
  geom_bar() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

ggplot(agrupades_df) +
  aes(x = Gene.symbol, fill = pais) +
  geom_bar() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
```

# Humann

HUMAnN (HMP Unified Metabolic Analysis Network) permet obtenir un perfil funcional de mostres microbianes a partir dels perfils genòmics obtinguts. En aquest tutorial s'utilitza la versiò 3.0.

Com amb els altres paquets, creem un ambient específic per a aquest programa:

```
conda create --name humannenv
conda activate hummanenv
conda install -c biobakery humann
```

HUMAnN necessita dues bases de dades per funcionar, i ens hem d'assegurar que les instal·lem dintre del seu ambient (o assenyalar la ruta cada cop que les utilitzem). És un proés llarg, o sigui que millor deixar-ho tota la nit.

```
humann_databases --download chocophlan full $INSTALL_LOCATION
humann_databases --download uniref uniref90_diamond $INSTALL_LOCATION
```

Alternativament, també podem instal·lar la base de dades uniref50, però no és indispensable:

```
humann_databases --download uniref uniref50_diamond $INSTALL_LOCATION
```

Independenment de la ruta que triem, HUMAnN ho recordarà cada cop que executi els scripts.

De nou, com que normalment treballem amb diverses mostres, estalviem temps si fem un script d'execució del programa en shell:

```
for file in *.fastq.gz; do
	humann -i $file -o hmp_subset --nucleotide-database /home/ordinador1/Documents/Alex/Software/humann_dbs/chocophlan --threads 100;
done
```

És un anàlisi molt lent, de l'ordre de 40 min per mostra de 2 gb aproximadament. Per tant, s'ha d'executar amb certa previsió. A més, genera una gran quantitat d'arxius intermitjos que ocupen molt d'espai, per tant també s'ha de preveure tenir prou espai al disc dur. De mitja, per cada mostra de 2gb d'output (F+R) genera uns 75 gb d'informació. Per altra banda, no cal analitzar totes les mostres a la vegada, es pot fer una a una i el resultat serà el mateix. És a dir, es pot interrompre el procés i continuar més endavant. Sigui com sigui, el resultat que ens interessa son 3 arxius que s'originen de cada mostra:

NOM_genefamilies.tsv
NOM_pathabundance.tsv
NOM_pathcoverage.tsv

D'aquests arxius ens interessen principalment els dos primers (genefamilies i pathabundance). El primer ens diu quins gens (i microorganismes) de les bases de dades s'han detectat a la mostra, mentre que el segon ens indica (quantificat) quines vies metabóliques es poden extrapolar a partir dels gens detectats.

Com que normalment treballarem amb diverses mostres, ens convé juntar les taules en una sola:

```
humann_join_tables -i hmp_subset -o hmp_subset_genefamilies.tsv --file_name genefamilies
humann_join_tables -i hmp_subset -o hmp_subset_pathabundance.tsv --file_name pathabundance
humann_join_tables -i hmp_subset -o hmp_subset_pathcoverage.tsv --file_name pathcoverage
```

Les dades d'HUMAnN ens venen donades per reads per kilobase (RPK). És interessant treballar amb dades normalitzades, ja sigui abans o després d'ajuntar les taules (no importa l'ordre). Per normalitzar tenim diferents opcions (veure manual d'HUMAnN). Nosaltres triem copies per milió (cpm) ja que és una de les més fàcils d'entendre i interpretar. L'script el repetim per les 3 merged tables que hem creat:

```
humann_renorm_table --input hmp_subset_genefamilies.tsv --output hmp_subset_genefamilies-cpm.tsv --units cpm --update-snames
humann_renorm_table --input hmp_subset_pathabundance.tsv --output hmp_subset_pathabundance-cpm.tsv --units cpm --update-snames
humann_renorm_table --input hmp_subset_pathcoverage.tsv --output hmp_subset_pathcoverage-cpm.tsv --units cpm --update-snames
```

La quantitat de rutes metabòliques detectades és potencialment enorme. Per tant per fer anàlisis més en profunditat necessitem saber quines rutes presenten diferències significatives en els diferents grups que estem estudiant. Per fer això podem utilitzar qualsevol eina d'anàlisi multivariant que ens agradi (com per exemple adonis) o podem utilitzar la que suggereix el tutorial d'HUMAnN: MaAsLin2

Al utilitzar MaAsLin2 convé desjerarquitzar els arxius d'HUMAnN per evitar una bogeria en els resultats i també un temps d'execució demencial. Això es pot fer amb el propi excel, filtrant només a nivell de les vies metabòliques i no a nivell dels microorganismes particulars. Les vies metabòliques quedaran resaltades encara que només hi hagi un microorganisme aportant aquestes diferencies, o sigui que no perdrem informació en aquest aspecte. 

MaAsLin2 és un paquet d'R que s'instal·la per BiocManager:

```
BiocManager::install("Maaslin2")
```

Llavors llegim les taules que hem obtingut d'HUMAnN, afegint un arxiu metadata que conté les variables que volem estudiar:

```
arxiu_metadata <- read.csv("RUTA_ARXIU_METADATA",
                           sep = "\t",
                           stringsAsFactors = FALSE,
                           row.names = 1)

arxiu_abundancies_retallades <- read.csv("RUTA_ARXIU_PATH_ABUNDANCES_MODIFICAT",
                              sep = "\t",
                              stringsAsFactors = FALSE,
                              row.names = 1)
```

Si tot va bé, podem executar la funció d'anàlisi, la qual no hauria de ser gaire exigent si hem filtrat. Si no hem filtrat pot trigar moltes hores a executar-se.

```
fit_data <- Maaslin2(input_data     = arxiu_abundancies_retallades,
                     input_metadata = arxiu_metadata,
                     min_prevalence = 0.1,
                     min_abundance = 0.0001,
                     output         = "RUTA_OUTPUT",
                     fixed_effects  = c("VARIABLES_ESTUDI"),
                     reference      = c("VARIABLE_AMB_MES_DE_DOS_ITEMS,ITEM_REFERENCIA"))
```

El resultat de MaAsLin2 ens indica quines vies metabòliques son les que estan significativament sobre o subexpressades d'acord a les agrupacions indicades. Aquests resultats son els que ens guiaran de cara a fer un filtre a les taules que ens ha entregat HUMAnN, en particular a la taula "hmp_subset_pathabundance.tsv".

En definitiva, amb aquestes taules i informació estadística ja podem fer alguns gràfics interessants amb el propi HUMAnN o portar-les a R i fer de les nostres. Atenció: potser caldrà fer una mica de filtratge depenent del que es vulgui estudiar, sobretot si es treballa amb R. HUMAnN segueix donant resultats jerarquitzats que no son lo més fàcil de treballar amb R. Si s'utilitzen les propies eines d'HUMAnN no hi hauria problema ja que ja tenen en compte questa jerarquització. Tot i així, aquestes eines son una mica més limitades però per altra banda son prou fàcils d'utilitzar. Com a exemple, si utilitzem la funció següent obtenim un gràfic prou informatiu:


```
humann_barplot --input hmp_subset_pathabundance.tsv --focal-metadata Country_Diagnosis --last-metadata Country_Diagnosis --output plot.png --focal-feature PWY-5030 --sort sum metadata --scaling logstack
```

Important: s'ha de crear la fila de metadata en l'arxiu del qual volguem crear el plot i que tingui el nom que fiquem a "-focal-metadata" i "--last-metadata". A "--focal-feature" hem de posar la via metabòlica que volguem estudiar amb el codi que tingui dintre de l'arxiu. En aquest cas hem estudiat "PWY-5030". El resultat és el següent gràfic que es guarda a la carpeta des d'on estiguem executant el codi:


Per suposat és interessant passar aquestes taules a R i, amb els resultats de l'anàlisi multivariant que ens ha donat MaAsLin2, fer gràfics més interessants. Primer passem a dataframes la taula on apareixen les taxonomies associades a cada via, i la taula on apareixen únicament els noms de les vies significatives indicades per MaAsLin2 

```

humann_spp <- read.csv("O:/Alliberar_espai_torres/hmp_subset_pathabundance-cpm2_abundances.tsv",
                           sep = "\t",
                           stringsAsFactors = FALSE,
                           row.names = 1)

humann_significant <- read.csv("O:/Alliberar_espai_torres/significant_results.tsv",
                           sep = "\t",
                           stringsAsFactors = FALSE)

```


