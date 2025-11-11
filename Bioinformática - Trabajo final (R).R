#SabrinaLeón_Trabajo2.R
# Trabajo final Bioinformática - Curso 25/26
# Análisis de parámetros biomédicos por tratamiento

# 1. Cargar librerías (si necesarias) y datos del archivo "datos_biomed.csv". (0.5 pts)
install.packages(c("tidyverse", "ggpubr", "rstatix"))
library(tidyverse) 
library(ggpubr)    
library(rstatix)    
datos <- read_csv("datos_biomed.csv")
head(datos)      #Para verificar que se nos abre el archivo

# 2. Exploración inicial con las funciones head(), summary(), dim() y str(). ¿Cuántas variables hay? ¿Cuántos tratamientos? (0.5 pts)
head(datos)
summary(datos)
dim(datos)  
str(datos)

n_variables <- ncol(datos)   #Número de variables
cat("Número de variables:", n_variables, "\n")
n_Tratamientos <- length(unique(datos$Tratamiento))  #Número de tratamientos
cat("Número de Tratamientos:", n_Tratamientos, "\n")

# 3. Una gráfica que incluya todos los boxplots por tratamiento. (1 pt)
vars_num <- datos %>% select(where(is.numeric)) %>% names()
datos_long <- datos %>%
  pivot_longer(cols = all_of(vars_num), names_to = "variable", values_to = "valor")
ggplot(datos_long, aes(x = Tratamiento, y = valor)) +
  geom_boxplot() +
  facet_wrap(~ variable, scales = "free_y") +
  labs(title = "Boxplots por tratamiento",
       x = "Tratamiento", y = "Valor") +
  theme_minimal()

# 4. Realiza un violin plot (investiga qué es). (1 pt)
# Un Violin plot es un tipo de gráfico que combina las características de un boxplot, es decir, un diagrama de caja, con un Kernel Density plot, en otras palabras una estimación de densidad. Este nos sirve para visualizar la distribución de una variable numérica, mostrando tanto las estadísticas de una forma resumida como la forma de distribución. 
# Violin plot de Glucosa por tratamiento
if("Glucosa" %in% names(datos)) {
ggplot(datos, aes(x = Tratamiento, y = Glucosa)) +
    geom_violin(trim = TRUE) +
    geom_jitter(width = 0.12, size = 1, alpha = 0.6) +
    labs(title = "Violin plot: Glucosa por tratamiento",
         x = "Tratamiento", y = "Glucosa") +
    theme_minimal() }

# Violin plot de Presión por tratamiento
if("Presion" %in% names(datos)) {
ggplot(datos, aes(x = Tratamiento, y = Presion)) +
    geom_violin(trim = TRUE) +
    geom_jitter(width = 0.12, size = 1, alpha = 0.6) +
    labs(title = "Violin plot: Presión por tratamiento",
         x = "Tratamiento", y = "Presión") +
    theme_minimal() }

# Violin plot de Colesterol por tratamiento
if("Colesterol" %in% names(datos)) {
ggplot(datos, aes(x = Tratamiento, y = Colesterol)) +
    geom_violin(trim = TRUE) +
    geom_jitter(width = 0.12, size = 1, alpha = 0.6) +
    labs(title = "Violin plot: Colesterol por tratamiento",
         x = "Tratamiento", y = "Colesterol") +
    theme_minimal() }

# 5. Realiza un gráfico de dispersión "Glucosa vs Presión". Emplea legend() para incluir una leyenda en la parte inferior derecha. (1 pt)
if(all(c("Glucosa","Presion","Tratamiento") %in% names(datos))) {
  Tratamiento <- unique(datos$Tratamiento)
  colores <- rainbow(length(Tratamiento))      # Para aplicar colores
  names(colores) <- Tratamiento
  plot(datos$Presion, datos$Glucosa,
       pch = 19,
       col = colores[as.character(datos$Tratamiento)],
       xlab = "Presión", ylab = "Glucosa",
       main = "Dispersión: Glucosa vs Presión por Tratamiento")
  legend("bottomright", legend = Tratamiento, col = colores, pch = 19, cex = 0.8) }

# 6. Realiza un facet Grid (investiga qué es): Colesterol vs Presión por tratamiento. (1 pt)
# Un facet grid es un tipo de gráfico de visualización de datos que nos permite dividir un conjunto de estos en subgráficos según los valores de una o dos variables categóricas, el cual nos permite tener más accesibilidad a la comparación de patrones o distribuciones entre distintos grupos.
if(all(c("Colesterol","Presion","Tratamiento") %in% names(datos))) {
ggplot(datos, aes(x = Presion, y = Colesterol)) +
    geom_point(aes(color = Tratamiento), alpha = 0.8) +
    geom_smooth(method = "lm", se = FALSE, linetype = "dashed") +
    facet_wrap(~ Tratamiento) +
    labs(title = "Colesterol vs Presión por Tratamiento",
         x = "Presión", y = "Colesterol") +
    theme_minimal() }

# 7. Realiza un histograma para cada variable. (0.5 pts)
ggplot(datos_long, aes(x = valor, fill = variable)) +
  geom_histogram(bins = 30, color = "black", alpha = 0.7) +  
  facet_wrap(~ variable, scales = "free", ncol = 3) +
  labs(title = "Histogramas por variable", x = "Valor", y = "Frecuencia") +
  theme_minimal() +
  theme(
    panel.spacing = unit(1, "cm"),        # Espacio entre las facetas
    strip.text = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
  )
  
# 8. Crea un factor a partir del tratamiento. Investiga factor(). (1 pt)
datos <- datos %>% mutate(Tratamiento_f = as.factor(Tratamiento))
levels(datos$Tratamiento_f)
str(datos$Tratamiento_f)

# 9. Obtén la media y desviación estándar de los niveles de glucosa por tratamiento. Emplea aggregate() o apply(). (0.5 pts)
# Con aggregate:
if("Glucosa" %in% names(datos)) {
agg_mean_sd <- aggregate(Glucosa ~ Tratamiento, data = datos,
    FUN = function(x) c(mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE)))
agg_mean_sd <- do.call(data.frame, agg_mean_sd)
names(agg_mean_sd) <- c("Tratamiento","Glucosa.mean","Glucosa.sd")
print(agg_mean_sd)

# Con dplyr, para que sea más legible el resultado
resumen_Glucosa <- datos %>%
group_by(Tratamiento) %>%
  summarise(n = n(),
     media_Glucosa = mean(Glucosa, na.rm = TRUE),
     sd_Glucosa = sd(Glucosa, na.rm = TRUE)) %>%
  arrange(Tratamiento)
print(resumen_Glucosa) }

# 10. Extrae los datos para cada tratamiento y almacenalos en una variable. Ejemplo todos los datos de Placebo en una variable llamada placebo. (1 pt)
# Crear dataframe 'placebo' con datos cuyo tratamiento sea "Placebo"
niveles_trat <- levels(as.factor(datos$Tratamiento))

# Crear variables por cada tratamiento (placebo, farmacoa, farmacob)
for(t in niveles_trat) {
  nm <- make.names(t)  # nombre válido en R
  assign(tolower(nm), datos %>% filter(Tratamiento == t)) }

# Para mostrar las variables creadas
cat("Variables creadas para cada tratamiento:\n")
print(tolower(make.names(niveles_trat)))

# 11. Evalúa si los datos siguen una distribución normal y realiza una comparativa de medias acorde. (1 pt)
# Test de normalidad por grupo (Shapiro-Wilk), en el caso de que n por grupo sea 5000, ya que este no soporta >5000
if("Glucosa" %in% names(datos)) {
normalidad_por_trat <- datos %>%
  group_by(Tratamiento) %>%
  summarise(
   n = n(),
    shapiro_p = ifelse(n >= 3 & n <= 5000,
       shapiro.test(Glucosa)$p.value,  # PROBLEMA: Glucosa no filtrada por grupo
            NA_real_) )

# Usar summarise con función de que reciba el vector del grupo
normalidad_por_trat <- datos %>%
  group_by(Tratamiento) %>%
  summarise(
   n = n(),
    shapiro_p = if(n >= 3 & n <= 5000) shapiro.test(Glucosa)$p.value else NA_real_ )
print(normalidad_por_trat)

# QQ-plot por grupo
ggqqplot(datos, x = "Glucosa", facet.by = "Tratamiento")

# Decisión
todos_p <- na.omit(normalidad_por_trat$shapiro_p)
if(length(todos_p) > 0 && all(todos_p > 0.05)) {
    cat("Todos los grupos parecen normales (Shapiro p>0.05). Proceder con ANOVA.\n")
    anova_gluc <- aov(Glucosa ~ Tratamiento, data = datos)
    print(summary(anova_gluc))
    print(TukeyHSD(anova_gluc))
} else {
    cat("Un grupo no parece normal. Realizar Kruskal-Wallis.\n")
    kw <- kruskal.test(Glucosa ~ Tratamiento, data = datos)
    print(kw)
    pw <- pairwise.wilcox.test(datos$Glucosa, datos$Tratamiento, p.adjust.method = "BH")
    print(pw) }}
    
# 12. Realiza un ANOVA sobre la glucosa para cada tratamiento. (1 pt)
# Ya calculado condicionalmente en el punto 11, en este ejercicio se muestra concretamente
if("Glucosa" %in% names(datos)) {
  anova_gluc <- aov(Glucosa ~ Tratamiento, data = datos)
  summary(anova_gluc)
  
# Si ANOVA es significativo usamos Tukey HSD
  tukey_res <- TukeyHSD(anova_gluc)
  print(tukey_res) }


