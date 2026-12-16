# Taller de ecología microbiana | De las exportaciones de QIIME 2 a R
# Abrir en RStudio. Trabajar en una sesión nueva y ejecutar selecciones
# con Ctrl+Enter. En cada PAUSA, discutir la respuesta antes de avanzar.
# No usar Source. Cada figura se revisa en pantalla antes de guardarla.
# Adaptado del tutorial de Jojy John, From QIIME 2 to R (20 abril 2026)
# https://jojyjohn28.github.io/blog/qiime2-to-r-visualization/
# Una sola vez en el entorno de análisis si hacen falta paquetes:
# install.packages(c("ggplot2","patchwork","ggrepel","scales","vegan"))
# El bloque opcional 06 utiliza ape y phyloseq (Bioconductor).
library(ggplot2)
library(patchwork)
library(ggrepel)
# Paleta de tratamientos compartida por todas las figuras.
pal <- c(PVC = "#126E81", PET = "#CA5727", PE = "#7153A2")
tema <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = "#E3E9ED"),
        panel.border = element_rect(colour = "#ABBCC7"),
        plot.title = element_text(face = "bold", colour = "#173347", size = 12),
        plot.subtitle = element_text(colour = "#456273", size = 9),
        plot.title.position = "plot", legend.title = element_blank(),
        strip.background = element_rect(fill = "#EAF0F4", colour = NA),
        strip.text = element_text(face = "bold"), axis.title.x = element_blank(),
        plot.margin = margin(8,10,8,10))

# 01. ¿Qué produjo QIIME 2? ----
# Situar el directorio de trabajo en la carpeta que contiene export/.
# En Nautilus, si hace falta, seleccionar esta línea y quitar el primer #.
# setwd("~/Escritorio/ejemplo_erik/qiime_16s_illumina")
getwd()
stopifnot(dir.exists("export"))
list.files("export", recursive = TRUE)
ruta <- "export/asv/feature-table-counts.tsv"
readLines(ruta, n = 3)
readLines("export/sample_metadata.tsv", n = 4)
readLines("export/taxonomy/taxonomy.tsv", n = 3)
# PAUSA. Localizar la línea de procedencia de BIOM y el encabezado #OTU ID.
# ¿Qué diferencia hay entre un conteo y el nombre de un taxón?

# 02. ¿Cuál es la unidad experimental? ----
# Conservar los identificadores tal como están, incluidos guiones y ceros.
meta <- read.delim("export/sample_metadata.tsv", check.names = FALSE,
                   colClasses = "character", quote = "", comment.char = "")
meta <- meta[!startsWith(meta[[1]], "#q2:"), , drop = FALSE]
names(meta)
meta
stopifnot(!anyNA(meta[[1]]), all(nzchar(meta[[1]])), !anyDuplicated(meta[[1]]))
rownames(meta) <- meta[[1]]
variable <- "plastic"
stopifnot(all(c(variable, "sex", "sterility") %in% names(meta)))
with(meta, table(plastic, sex))
with(meta, table(plastic, sterility))
# PVC coincide con m/n. PET y PE coinciden con f/y.
# Comparar los grupos observados no permite aislar el efecto de PVC.
stopifnot(variable %in% names(meta))
table(meta[[variable]], useNA = "always")
# PAUSA. ¿Qué recibió el tratamiento? Si varios individuos comparten un
# tanque tratado como unidad, no ejecutar las pruebas de permutación del 10.

# 03. ¿Cuántas lecturas representa cada muestra? ----
# Saltar solo la línea descriptiva. Nunca descartar el encabezado #OTU ID.
salto <- as.integer(startsWith(readLines(ruta, n = 1), "# Constructed"))
tabla <- read.delim(ruta, skip = salto, row.names = 1, check.names = FALSE,
                    quote = "", comment.char = "")
dim(tabla)
head(tabla[, seq_len(min(3, ncol(tabla))), drop = FALSE])
X <- as.matrix(tabla)
stopifnot(is.numeric(X), all(is.finite(X)), all(X >= 0), all(X == floor(X)),
          !anyDuplicated(colnames(X)), all(colSums(X) > 0))
sum(X)
sort(colSums(X))
head(sort(rowSums(X), decreasing = TRUE))
# PAUSA. Explicar por qué colSums cuenta lecturas por muestra y por qué
# colSums(X > 0) cuenta ASVs observadas. Calcular ambas para la primera.
sum(X[, 1])
sum(X[, 1] > 0)
resumen <- data.frame(Muestra = colnames(X), Lecturas = colSums(X),
                      ASVs_observadas = colSums(X > 0))
resumen
summary(resumen)
# Referencia histórica de esta corrida: 172 ASVs, 9 muestras, 214957 lecturas.
# Si hay diferencias, investigar la versión de la tabla, sin forzar cifras.

# 04. ¿Coinciden los nombres y el orden? ----
ids <- colnames(X)
setdiff(ids, rownames(meta))  # muestras sin información
setdiff(rownames(meta), ids)  # por ejemplo, controles excluidos
identical(ids, rownames(meta))
# PAUSA. ¿Por qué puede dar FALSE aunque los dos setdiff estén vacíos?
stopifnot(all(ids %in% rownames(meta)))
meta <- meta[ids, , drop = FALSE]
stopifnot(identical(ids, rownames(meta)))
grupo <- factor(toupper(trimws(meta[[variable]])), levels = names(pal))
stopifnot(all(table(grupo) == 3))
stopifnot(length(grupo) == ncol(X), nlevels(grupo) == 3, !anyNA(grupo), all(nzchar(levels(grupo))))
table(grupo)
resumen$Plastico <- grupo
resumen[order(resumen$Lecturas), ]
data.frame(Muestra = ids, Grupo = grupo, Lecturas = colSums(X))
# 04b. Abreviar únicamente las etiquetas visibles. Mantener los IDs para cruces.
corto <- sub("_S[0-9]+_L[0-9]+$", "", ids)
stopifnot(!anyDuplicated(corto))
resumen$Etiqueta <- factor(corto, levels = corto[order(grupo, corto)])
resumen
# Figura de profundidad final. Las barras parten de cero.
barras <- function(datos, valor, titulo, eje) {
  ggplot(datos, aes(Etiqueta, .data[[valor]], fill = Plastico)) +
    geom_col(width = 0.77) +
    scale_fill_manual(values = pal) +
    scale_y_continuous(labels = scales::label_number(big.mark = " ", accuracy = 1),
                       expand = expansion(mult = c(0, .12))) +
    labs(title = titulo, y = eje) + tema +
    theme(axis.text.x = element_text(angle = 50, hjust = 1), legend.position = "bottom")
}
p_final <- barras(resumen, "Lecturas", "Profundidad final", "Lecturas") +
  geom_hline(yintercept = 8000, linetype = 2, colour = "#233947") +
  labs(subtitle = "Línea de referencia a 8 000 lecturas")
p_profundidad <- p_final +
  geom_text(aes(label = format(Lecturas, big.mark = " ", trim = TRUE)),
            vjust = -.7, size = 3.5)
p_profundidad
p_asv <- barras(resumen, "ASVs_observadas", "Riqueza sin rarefactar", "ASVs detectadas")
p_asv
# 04c. El archivo de DADA2 registra una etapa anterior al filtro taxonómico.
qc <- read.delim("export/denoising/stats.tsv", check.names = FALSE,
                 colClasses = "character", comment.char = "", quote = "")
names(qc)
qc <- qc[!startsWith(qc[[1]], "#q2:"), , drop = FALSE]
names(qc) <- gsub("[^a-z0-9]+", "_", tolower(names(qc)))
stopifnot(!anyDuplicated(qc[[1]]), all(ids %in% qc[[1]]),
          all(c("input","non_chimeric") %in% names(qc)))
qc <- qc[match(ids, qc[[1]]), , drop = FALSE]
resumen$Entrada <- as.numeric(qc$input)
resumen$Retenidas <- as.numeric(qc$non_chimeric)
stopifnot(all(is.finite(resumen$Entrada)), all(resumen$Entrada > 0),
          all(is.finite(resumen$Retenidas)), all(resumen$Retenidas >= resumen$Lecturas),
          all(resumen$Retenidas <= resumen$Entrada))
resumen$Retencion <- round(100 * resumen$Retenidas / resumen$Entrada, 1)
resumen
p_dada <- barras(resumen, "Retenidas", "Lecturas sin quimeras", "Pares retenidos") +
  labs(subtitle = "DADA2 antes del filtro taxonómico")
p_dada
fig_qc <- (p_dada | p_final | p_asv) + plot_layout(guides = "collect")
fig_qc <- fig_qc & theme(legend.position = "bottom")
fig_qc
# PAUSA. ¿Qué muestras quedarían fuera a 30000 lecturas? ¿Y a 8000?
ids[colSums(X) < 30000]
ids[colSums(X) < 8000]

# 05. ¿Cómo se vincula cada ASV con SILVA? ----
tax <- read.delim("export/taxonomy/taxonomy.tsv", check.names = FALSE,
                  quote = "", comment.char = "", colClasses = "character")
names(tax)
stopifnot("Taxon" %in% names(tax), !anyDuplicated(tax[[1]]))
setdiff(rownames(X), tax[[1]])
length(setdiff(tax[[1]], rownames(X)))
# Puede sobrar taxonomía asignada antes de filtrar. No deben faltar ASVs.
pos <- match(rownames(X), tax[[1]])
stopifnot(!anyNA(pos))
tax <- tax[pos, , drop = FALSE]
stopifnot(identical(tax[[1]], rownames(X)), !anyNA(tax$Taxon))
tax$Taxon[1]
partes <- strsplit(tax$Taxon, "; *")
partes[[1]]
table(lengths(partes))
# PAUSA. Confirmar que las posiciones corresponden a los rangos SILVA.
# Completar linajes cortos con NA conserva la fila original.
TAX <- t(vapply(partes, function(x) x[1:7], character(7)))
rownames(TAX) <- rownames(X)
colnames(TAX) <- c("Dominio","Filo","Clase","Orden","Familia","Genero","Especie")
TAX[] <- sub("^([a-z]|D_[0-9]+)__", "", TAX)
TAX[TAX == ""] <- NA
head(TAX)
sum(is.na(TAX[, "Genero"]))
# Medimos campos no vacíos. Una etiqueta genérica como uncultured
# puede ocupar un campo aunque no identifique un género concreto.
asignacion <- data.frame(Rango = colnames(TAX),
                         ASVs_con_campo = colSums(!is.na(TAX)),
                         Porcentaje = round(100 * colMeans(!is.na(TAX)), 2))
asignacion
sin_genero <- is.na(TAX[, "Genero"])
porcentaje_asv <- 100 * mean(sin_genero)
porcentaje_lecturas <- 100 * sum(X[sin_genero, , drop = FALSE]) / sum(X)
round(c(ASVs = porcentaje_asv, Lecturas = porcentaje_lecturas), 2)
# PAUSA. ¿El porcentaje de ASVs sin género es igual al de lecturas sin género?
round(100 * colSums(X[sin_genero, , drop = FALSE]) / colSums(X), 2)
# PAUSA. ¿Una ASV sin género asignado debe desaparecer del denominador?

# 06. Integración opcional con phyloseq ----
# Si faltan paquetes, se puede continuar directamente en 07.
arbol <- ape::read.tree("export/tree/tree.nwk")
length(arbol$tip.label)
ape::is.rooted(arbol)
setdiff(rownames(X), arbol$tip.label)
setdiff(arbol$tip.label, rownames(X))
stopifnot(setequal(arbol$tip.label, rownames(X)), !anyDuplicated(arbol$tip.label))
ps <- phyloseq::phyloseq(phyloseq::otu_table(X, taxa_are_rows = TRUE),
                         phyloseq::tax_table(TAX), phyloseq::sample_data(meta), arbol)
ps
stopifnot(phyloseq::ntaxa(ps) == nrow(X), phyloseq::nsamples(ps) == ncol(X))
# PAUSA. Verificar qué componentes quedaron en ps y cuántas ASVs conserva.

# 07. Composición por individuo ----
P <- sweep(X, 2, colSums(X), "/")
colSums(P)
stopifnot(all(abs(colSums(P) - 1) < 1e-8))
filo <- TAX[, "Filo"]
filo[is.na(filo)] <- "Sin filo asignado"
Filos <- rowsum(P, filo)
Filos <- Filos[order(rowMeans(Filos), decreasing = TRUE), , drop = FALSE]
round(100 * head(Filos), 2)
# Mostrar los ocho nombres más abundantes por media entre individuos.
# Separar los rangos vacíos de los taxones minoritarios. Se agrupan por
# nombre, por lo que etiquetas genéricas repetidas no equivalen a un linaje.
composicion <- function(rango, n = 8) {
  etiqueta <- TAX[, rango]
  etiqueta[is.na(etiqueta)] <- "Sin asignar"
  a <- rowsum(P, etiqueta)
  medias <- sort(rowMeans(a), decreasing = TRUE)
  top <- head(setdiff(names(medias), "Sin asignar"), n)
  categorias <- ifelse(rownames(a) %in% c(top,"Sin asignar"), rownames(a), "Otros")
  b <- rowsum(a, categorias)
  niveles <- intersect(c(top, "Otros", "Sin asignar"), rownames(b))
  stopifnot(all(abs(colSums(b) - 1) < 1e-8))
  d <- data.frame(Taxon = factor(rep(rownames(b), ncol(b)), levels = niveles),
                  Fraccion = as.vector(b), Etiqueta = rep(resumen$Etiqueta, each = nrow(b)),
                  Plastico = rep(grupo, each = nrow(b)))
  colores <- c(setNames(hcl.colors(max(1,length(top)), "Dark 3")[seq_along(top)], top),
               Otros = "#C3CFD4", "Sin asignar" = "#53616A")
  ggplot(d, aes(Etiqueta, Fraccion, fill = Taxon)) +
    geom_col(width = .9, colour = "white", linewidth = .12) +
    facet_grid(. ~ Plastico, scales = "free_x", space = "free_x") +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1),
                       breaks = seq(0,1,.25), expand = c(0,0)) +
    scale_fill_manual(values = colores, guide = guide_legend(ncol = 2, byrow = TRUE)) +
    labs(title = rango, y = "Abundancia relativa") + tema +
    theme(legend.position = "bottom", legend.text = element_text(size = 8),
          legend.key.size = grid::unit(3.5,"mm"), axis.text.x = element_text(angle = 45,hjust = 1))
}
p_filo <- composicion("Filo")
p_filo
p_familia <- composicion("Familia")
p_familia
p_genero <- composicion("Genero") + labs(title = "Género")
p_genero
# Los colores de taxones se interpretan dentro de cada panel.
fig_tax <- p_filo | p_familia | p_genero
fig_tax
# PAUSA. ¿Se repite el patrón en las tres réplicas? ¿Qué cambia si una
# muestra aporta muchas más lecturas? Comparar media y proporción agrupada.
rowMeans(Filos)[1]
sum(X[filo == rownames(Filos)[1], , drop = FALSE]) / sum(X)

# 08. Diversidad alfa | aprovechar los vectores exportados ----
# Primero identificar el conjunto de muestras de CADA exportación.
# No cambiar X, meta, ids ni grupo. No imputar índices faltantes con cero.
alfa_nombres <- c("observed_features", "shannon", "evenness", "faith_pd")
beta_nombres <- c("bray_curtis", "jaccard", "weighted_unifrac", "unweighted_unifrac")
archivos <- c(file.path("export", alfa_nombres, "alpha-diversity.tsv"),
              file.path("export", beta_nombres, "distance-matrix.tsv"))
data.frame(Archivo = archivos, Disponible = file.exists(archivos))
stopifnot(all(file.exists(archivos)))
revisar <- function(f) {
  d <- read.delim(f, check.names = FALSE, colClasses = "character",
                  quote = "", comment.char = "")
  muestras <- d[[1]]
  stopifnot(!anyDuplicated(muestras), !anyNA(muestras))
  if (basename(f) == "distance-matrix.tsv") {
    stopifnot(setequal(muestras, names(d)[-1]), ncol(d) == nrow(d) + 1)
  }
  muestras
}
listas <- lapply(archivos, revisar)
names(listas) <- basename(dirname(archivos))
revision <- data.frame(Metrica = names(listas), N = lengths(listas),
                       Faltan = sapply(listas, function(x) paste(setdiff(ids, x), collapse = ", ")),
                       Sobran = sapply(listas, function(x) paste(setdiff(x, ids), collapse = ", ")))
print(revision, row.names = FALSE)
# PAUSA. Si difieren los conjuntos, revisar procedencia antes de integrar.
# Confirmar en QIIME 2 la profundidad y tabla usadas. No se deducen del TSV.
mismos <- vapply(listas, function(x) setequal(x, listas[[1]]), logical(1))
presencia <- sapply(listas, function(x) ids %in% x)
rownames(presencia) <- ids
presencia
# FALSE indica una ausencia en la exportación, no una abundancia cero.
if (!all(mismos) || !all(listas[[1]] %in% ids)) {
  stop("Revisar la tabla de presencia. Las métricas no coinciden entre sí o contienen IDs ajenos a X. Detener los bloques 08 a 10.")
}
ids_div <- ids[ids %in% listas[[1]]]
grupo_div <- droplevels(grupo[match(ids_div, ids)])
table(Plastico = grupo, En_diversidad = ids %in% ids_div)
table(grupo_div)
if (length(ids_div) < length(ids)) {
  message("Diversidad exploratoria. Fuera del conjunto: ",
          paste(setdiff(ids, ids_div), collapse = ", "))
  print(resumen[!ids %in% ids_div, , drop = FALSE])
}
# Si faltan muestras, avanzar solo para explorar ese subconjunto explícito.
# Para el análisis de las nueve, usar los índices y distancias de la corrida
# que conserve nueve y verificar que procedan de la misma rarefacción.
archivo <- "export/shannon/alpha-diversity.tsv"
readLines(archivo, n = 4)
# Leer primero uno. El segundo campo contiene el índice, sin importar su nombre.
leer_indice <- function(archivo) {
  d <- read.delim(archivo, check.names = FALSE, colClasses = "character")
  stopifnot(ncol(d) == 2, !anyDuplicated(d[[1]]))
  print(setdiff(ids_div, d[[1]]))
  stopifnot(setequal(ids_div, d[[1]]))
  valor <- as.numeric(d[[2]][match(ids_div, d[[1]])])
  stopifnot(all(is.finite(valor)))
  valor
}
H <- leer_indice(archivo)
H
S <- leer_indice("export/observed_features/alpha-diversity.tsv")
J <- leer_indice("export/evenness/alpha-diversity.tsv")
PD <- leer_indice("export/faith_pd/alpha-diversity.tsv")
alfa <- data.frame(Muestra = ids_div, Grupo = grupo_div, Observadas = S,
                   Shannon = H, Pielou = J, Faith_PD = PD)
alfa
cbind(Original = colSums(X[, ids_div, drop = FALSE] > 0), Rarefactada = S)
# PAUSA. ¿Por qué puede disminuir la riqueza? No usar exp(H) sin verificar
# la base del logaritmo. J = H / log(S) permite revisar la coherencia.
cbind(Pielou = J, Natural = H / log(S), Base2 = H / log2(S))
# Hill q1 a partir de J y S, independiente de la base de Shannon.
alfa$q1 <- S^J
alfa
# Con dos o tres individuos, mostrar cada valor y la mediana del grupo.
# La posición horizontal separa las réplicas. No estimar densidades con tan pocos puntos.
alfa$ID <- corto[match(ids_div, ids)]
alfa$x <- as.integer(grupo_div) +
  ave(seq_along(ids_div), grupo_div, FUN = function(i) seq(-.19,.19,length.out = length(i)))
puntos <- function(valor, titulo) {
  med <- aggregate(alfa[[valor]], list(Grupo = alfa$Grupo), median)
  med$pos <- as.integer(med$Grupo)
  ggplot(alfa, aes(x, .data[[valor]], colour = Grupo)) +
    geom_segment(data = med, aes(x = pos - .27, xend = pos + .27, y = x, yend = x),
                 inherit.aes = FALSE, linewidth = .65, colour = "#1A2E38") +
    geom_point(size = 2.8) +
    scale_colour_manual(values = pal) +
    scale_x_continuous(breaks = seq_along(levels(grupo_div)), labels = levels(grupo_div),
                       expand = expansion(add = .45)) +
    labs(title = titulo, y = NULL) + tema + theme(legend.position = "none")
}
p_s <- puntos("Observadas", "ASVs observadas")
p_h <- puntos("Shannon", "Shannon")
p_j <- puntos("Pielou", "Equitatividad de Pielou")
p_pd <- puntos("Faith_PD", "Diversidad filogenética de Faith")
nota <- paste("Muestras de diversidad", nrow(alfa), "de", length(ids),
              " |  PVC, PET, PE", paste(as.integer(table(grupo[ids %in% ids_div])), collapse = " / "))
fig_alfa <- ((p_s | p_h) / (p_j | p_pd)) +
  plot_annotation(title = "Diversidad alfa", subtitle = nota,
                  caption = "Cada punto representa un individuo. La línea indica la mediana.")
fig_alfa
# PAUSA. ¿Mayor riqueza implica mayor equitatividad? Identificar dos ejemplos.

# 09. Diversidad beta | una matriz a la vez ----
metrica <- "bray_curtis"
# Para comparar, cambiar arriba a jaccard, weighted_unifrac o unweighted_unifrac
# y volver a ejecutar desde la línea siguiente. Conservar las notas de cada una.
archivo_dist <- file.path("export", metrica, "distance-matrix.tsv")
readLines(archivo_dist, n = 2)
M <- as.matrix(read.delim(archivo_dist, row.names = 1, check.names = FALSE,
                          comment.char = "", quote = ""))
stopifnot(setequal(ids_div, rownames(M)), setequal(ids_div, colnames(M)),
          !anyDuplicated(colnames(M)))
M <- M[ids_div, ids_div]
round(M, 3)
stopifnot(is.numeric(M), all(is.finite(M)), all(M >= 0),
          isSymmetric(M, tol = 1e-8), all(abs(diag(M)) < 1e-8))
D <- as.dist(M)
# PAUSA. Encontrar el par más parecido fuera de la diagonal.
which(M == min(D) & lower.tri(M), arr.ind = TRUE)
# Alternativa composicional opcional. Seleccionar SOLO estas líneas para
# sustituir D. La elección de 0.5 para ceros puede afectar a las ASVs raras.
# L <- log(X[, ids_div, drop = FALSE] + 0.5)
# CLR <- sweep(L, 2, colMeans(L), "-")
# D <- dist(t(CLR))
# metrica <- "Aitchison"

# 09b. Ordenación de la distancia seleccionada ----
stopifnot(max(D) > 0)
pcoa <- cmdscale(D, k = 2, eig = TRUE)
pcoa$eig
stopifnot(ncol(pcoa$points) == 2)
porcentaje <- 100 * pcoa$eig[1:2] / sum(pcoa$eig[pcoa$eig > 0])
coords <- data.frame(Eje1 = pcoa$points[,1], Eje2 = pcoa$points[,2],
                     Grupo = grupo_div, ID = alfa$ID)
nombre <- c(bray_curtis = "Bray-Curtis", jaccard = "Jaccard",
            weighted_unifrac = "UniFrac ponderada", unweighted_unifrac = "UniFrac no ponderada",
            Aitchison = "Aitchison")
p_beta <- ggplot(coords, aes(Eje1, Eje2, colour = Grupo, shape = Grupo)) +
  geom_hline(yintercept = 0, colour = "#CBD6DC", linetype = 3) +
  geom_vline(xintercept = 0, colour = "#CBD6DC", linetype = 3) +
  geom_point(size = 3.5) +
  geom_text_repel(aes(label = ID), seed = 42, size = 3, max.overlaps = Inf,
                  show.legend = FALSE, min.segment.length = 0) +
  scale_colour_manual(values = pal) + coord_equal() +
  labs(title = paste("PCoA  | ", nombre[[metrica]]),
       x = sprintf("Eje 1 (%.1f%%)", porcentaje[1]),
       y = sprintf("Eje 2 (%.1f%%)", porcentaje[2])) + tema +
  theme(axis.title.x = element_text(), legend.position = "bottom")
p_beta
# Sin elipses. Cada grupo contiene como máximo tres individuos.
# 09c. Figura integrada. Recrear este bloque si se cambia la distancia.
fila1 <- (p_dada | p_final | p_asv) + plot_layout(guides = "collect")
fila1 <- fila1 & theme(legend.position = "bottom")
fila2 <- ((p_s | p_h) / (p_j | p_pd)) | p_beta
panel <- (fila1 / fila2 / fig_tax) + plot_layout(heights = c(1,1.55,1.65)) +
  plot_annotation(title = "Comunidades bacterianas por tipo de plástico",
                  subtitle = paste("Tabla final", nrow(X), "ASVs en", ncol(X), "muestras    |   ", nota),
                  caption = paste("Diversidad alfa: puntos individuales y mediana. PCoA: porcentaje de autovalores positivos.",
                                  "Composición: hasta ocho taxones por rango. Los colores cambian entre rangos.", sep = "\n"),
                  theme = theme(plot.title = element_text(size = 19, face = "bold", colour = "#173347")))
panel
# 09d. Guardado manual. Elegir una carpeta nueva si se repite la sesión.
# Estas líneas crean archivos únicamente al seleccionarlas.
destino <- "figuras_16S"
dir.create(destino, showWarnings = FALSE)
guardar <- function(grafico, nombre_base, ancho, alto) {
  base <- file.path(destino, nombre_base)
  ggsave(paste0(base,".pdf"), plot = grafico, width = ancho, height = alto, bg = "white")
  ggsave(paste0(base,".png"), plot = grafico, width = ancho, height = alto, dpi = 300, bg = "white")
}
guardar(p_profundidad, "00_profundidad", 9, 4.6)
guardar(fig_qc, "01_control", 15, 5)
guardar(fig_tax, "02_composicion", 18, 7)
guardar(fig_alfa, "03_alfa", 9, 7)
guardar(p_beta + labs(subtitle = nota), paste0("04_",metrica), 9, 7)
guardar(panel, paste0("05_panel_",metrica), 18, 19)
# PAUSA. Los porcentajes usan solo autovalores positivos. Si hay negativos,
# la representación euclidiana es aproximada. ¿Coincide el par del paso 09?

# 10. Inferencia global opcional | solo con unidades independientes ----
# Antes de continuar, discutir si es válido intercambiar etiquetas sin bloques.
# Con 3 contra 3, evitar contrastes por pares. Elegir una métrica primaria.
# Este ejercicio está diseñado para el conjunto completo de 3 x 3.
# Si falta una muestra, omitir el bloque 10 y pasar directamente al 11.
if (length(ids_div) != 9 || !all(table(grupo_div) == 3)) {
  stop("El diseño 3 x 3 está incompleto. Saltar al bloque 11.")
}
# Evaluamos asociación global. No atribuir las diferencias solo al plástico.
diseno <- data.frame(grupo_div = grupo_div, row.names = ids_div)
stopifnot(identical(attr(D, "Labels"), rownames(diseno)))
set.seed(1601)
prueba <- vegan::adonis2(D ~ grupo_div, data = diseno, permutations = 9999)
prueba
# PAUSA. Ubicar R2, pseudo-F y p. ¿Qué proporción de la variación se asocia con el grupo?
dispersion <- vegan::betadisper(D, grupo_div, type = "centroid")
dispersion$distances
alfa$Distancia <- as.numeric(dispersion$distances[ids_div])
p_disp <- puntos("Distancia", "Distancia al centroide")
p_disp
p_resultado <- p_beta + labs(subtitle = sprintf("PERMANOVA global  |  R² = %.3f    p = %.4f",
                                                prueba$R2[1], prueba[["Pr(>F)"]][1]))
p_resultado
guardar(p_resultado, paste0("06_permanova_", metrica), 9, 7)
set.seed(1601)
vegan::permutest(dispersion, permutations = 9999)
# PAUSA. Discutir dispersión y posición. Un p alto con 3 réplicas no prueba
# igualdad. Si se prueban varias distancias, guardar sus p y ajustar por familia.

# 11. Microbioma núcleo | cambiar un umbral cada vez ----
# Retomar P con todas las muestras originales, independientemente del bloque 08.
stopifnot(identical(colnames(P), ids), length(grupo) == ncol(P))
table(grupo)
umbral <- 0.001  # 0.1% de abundancia relativa dentro de cada muestra
detectada <- P >= umbral
prev <- rowMeans(detectada)
table(rowSums(detectada))
sum(prev >= 0.8)
# PAUSA. ¿Cuántas detecciones hacen falta para alcanzar 80% de 9?
ceiling(0.8 * ncol(P))
primero <- levels(grupo)[1]
primero
table(rowSums(detectada[, grupo == primero, drop = FALSE]))
# Generalizar el cálculo anterior a todos los tratamientos.
por_grupo <- sapply(levels(grupo), function(g) {
  rowMeans(detectada[, grupo == g, drop = FALSE])
})
head(por_grupo)
colSums(por_grupo == 1)
colSums(por_grupo >= 2/3)
nucleo <- data.frame(ASV = rownames(P), Genero = TAX[, "Genero"],
                     Global = prev, por_grupo, check.names = FALSE)
head(nucleo[order(-prev), ])
exclusiva <- por_grupo[, 1] >= 2/3 & rowSums(por_grupo > 0) == 1
nucleo[exclusiva, , drop = FALSE]
# PAUSA. Repetir con 0.0001 y 0.01. ¿Qué ASVs permanecen en el núcleo?
# "Exclusiva" significa detectada solo en ese grupo al umbral seleccionado.
# Guardar manualmente si interesa, eligiendo un nombre nuevo para cada umbral.
# write.table(nucleo, "nucleo_0.001.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
sessionInfo()

