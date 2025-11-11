#############################################################################
#
# PRACTICA R
#
# Expresión diferencial de genes de ratón
# Microarray de Affymetrix (Affymetrix Murine Genome U74A version 2 MG_U74Av2
# Origen de los datos: GEO GSE5583 (http://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5583)
# Publicación: Mol Cell Biol 2006 Nov;26(21):7913-28.  16940178 (http://www.ncbi.nlm.nih.gov/pubmed/16940178)
#
# Muestras: 3 Wild Type x 3 Histone deacetylase 1 (HDAC1)
#
# R código original (credits): Ahmed Moustafa
#
#
##############################################################################

# Instalar RCurl

if (!requireNamespace("BiocManager"))
    install.packages("BiocManager")
BiocManager::install("RCurl")

# Si esto falla, que seguro lo hace tratar de instalarlo usando el menú, Paquetes, Servidor Spain A Coruña, RCurl

# Cargamos el paquete y los datos
library(RCurl)
url = getURL ("http://bit.ly/GSE5583_data", followlocation = TRUE)
data = as.matrix(read.table (text = url, row.names = 1, header = T))#Lee el archivo que nos acabamos de descargar

# Chequeamos las dimensiones de los datos, y vemos las primeras y las últimas filas
dim(data)
head(data)
tail(data)

# Hacemos un primer histograma para explorar los datos
hist(data, col = "gray", main="GSE5583 - Histogram")

# Transformamos los datos con un logaritmo 
# ¿Qué pasa si hacemos una transformación logarítima de los datos? ¿Para qué sirve?
# Estos nos permiten visualizar los datos de mejor forma. Si lo utilizamos para analizar, no funcionaría, ya que estaríamos introduciendo un error y para hacer un análisis, necesitamos los datos en bruto.
data2 = log2(data)
hist(data2, col = "gray", main="GSE5583 (log2) - Histogram")


# Hacemos un boxplot con los datos transformados. ¿Qué significan los parámetros que hemos empleado?
# Lo parámetros indican: boxplot--tipo de gráfica; data2--de donde cogemos los datos (datos logarítmicos); col--color; main-- título del gráfico.
# El comando las = 2, sirve para poner el nombre de los datos del eje x alineados con la rayita de cada muestra.
# ¿Qué es un boxplot?
# Dicho gráfico nos recoge diferentes datos estadísticos como serían la mediana, los rangos intercuartílicos 1 y 3, las varianzas y los outlayers. 
# Los diferentes colores representan las columnas, siendo así los azules las muestras wildtype y las naranjas los knockout
boxplot(data2, col=c("blue", "blue", "blue",
	"orange", "orange", "orange"),
	main="GSE5583 - boxplots", las=2)
boxplot(data, col=c("blue", "blue", "blue",
	"orange", "orange", "orange"),
	main="GSE5583 - boxplots", las=2)
 	
# Hacemos un hierarchical clustering de las muestras basándonos en un coeficiente de correlación ç
# de los valores de expresión. ¿Es correcta la separación?
# La separación es correcta porque las agrupaciones wt y ko no se juntan, estas aparecen separadas y agrupadas entre ellas correctamente, es decir, los wt juntos y todos los ko juntos.
hc = hclust(as.dist(1-cor(data2)))
#comando para hacer los clust
plot(hc, main="GSE5583 - Hierarchical Clustering")
#Clasificación de muestras en función de la expresión, sirve para comprobar que el resultado está saliendo bien. 

#######################################
# Análisis de Expresión Diferencial   #
#######################################

head (data)

# Primero separamos las dos condiciones. ¿Qué tipo de datos has generado? 
#Hemos generado una matriz de datos
wt <- data[,1:3]
#Antes de la coma nos indica las filas, al no indicar nada en la zona previa a la coma, indicaría que seleccionamos todas las filas, así como lo de después de la coma nos indicaría las columnas
ko <- data[,4:6]
class(wt) # Este comando lo utilizamos para saber qué tipo de datos obtenemos

head (wt)
head (ko)

# Calcula las medias de las muestras para cada condición. Usa apply
# En este caso, el 1 nos indica las filas y el 2 las columnas

wt.mean = apply(wt, 1, mean)
ko.mean = apply(ko, 1, mean)
head(wt.mean)
head(ko.mean)

# ¿Cuál es la media más alta? 37460.5
limit = max(wt.mean, ko.mean)
limit

# Ahora hacemos un scatter plot (gráfico de dispersión)
# Este lo usamos en función de las medias de los wildtype
# Los límites seponen con xlim e ylim
plot(ko.mean ~ wt.mean, xlab = "WT", ylab = "KO",
	main = "GSE5583 - Scatter", xlim = c(0, limit), ylim = c(0, limit))
# Añadir una línea diagonal con abline
abline(0, 1, col = "red")

# ¿Eres capaz de añadirle un grid?
grid()
#abline(a, b): línea de pendiente b y ordenada en el origen a
#abline(h=y): línea horizontal
#abline(v=x): línea vertical
#abline(1, 2, col = "red")     # línea y = 2x + 1
#abline(h = 2, col = "green")  # línea y = 2
#abline(v = 3, col = "violet") # línea x = 3
abline(1, 2, col = "red")     # línea y = 2x + 1
abline(h = 2, col = "green")  # línea y = 2
abline(v = 3, col = "violet") # línea x = 3

# Calculamos la diferencia entre las medias de las condiciones
diff.mean = wt.mean - ko.mean

# Hacemos un histograma de las diferencias de medias
hist(diff.mean, col = "gray")
# esto es un vector

# Calculamos la significancia estadística con un t-test.
# Si los valores siguen una distribución normal, podríamos hacer un t-test, si no, deberíamos usar un wilcoxon u otro tipo de test estadístico
# Primero crea una lista vacía para guardar los p-values
# Segundo crea una lista vacía para guardar las estadísticas del test.
# OJO que aquí usamos los datos SIN TRANSFORMAR. ¿Por qué? Porque "data2" tiene valores logarítimicos y para realizar estudio estadístico, necesitamos los valores en bruto, que son nuestro "data"
# ¿Cuántas valores tiene cada muestra? 12488
pvalue = NULL 
tstat = NULL 
for(i in 1 : nrow(data)) { #Para cada gen
	x = wt[i,] # Gene wt número i, las tres replicas de cada gen
	y = ko[i,] # Gene ko número i, las tres replicas de cada gen
	
	# Hacemos el test
	t = t.test(x, y)
	
	# Añadimos el p-value a la lista
	pvalue[i] = t$p.value
	# Añadimos las estadísticas a la lista
	tstat[i] = t$statistic
}

head(pvalue)

# Ahora comprobamos que hemos hecho TODOS los cálculos
length(pvalue)

# Hacemos un histograma de los p-values.
# ¿Qué pasa si le ponemos con una transformación de -log10?
# Al transformar los datos de brutos a logarítimicos, la distribución de datos se organiza en una escala donde es más fácil poder observar la distribución de datos, es decir, donde encontramos más o menos datos. Donde encontremos más, observaremos la mayor parte de nuestros datos y donde veamos una barra más baja significa que hay menos datos y este nos proporcionará una mejor visualización
hist(pvalue,col="gray")
hist(-log10(pvalue), col = "gray")

# Hacemos un volcano plot. Aquí podemos meter la diferencia de medias y la significancia estadística
plot(diff.mean, -log10(pvalue), main = "GSE5583 - Volcano")

# Queremos establecer que el mínimo para considerar una diferencia significativa, es con una diferencia de 2 y un p-value de 0.01
# ¿Puedes representarlo en el gráfico?
diff.mean_cutoff = 2
pvalue_cutoff = 0.01
abline(v = diff.mean_cutoff, col = "blue", lwd = 3)
#abline(v = -diff.mean_cutoff, col = "red", lwd = 3)
abline(h = -log10(pvalue_cutoff), col = "green", lwd = 3)

# Ahora buscamos los genes que satisfagan estos criterios
# Primero hacemos el filtro para la diferencia de medias (fold)
filter_by_diff.mean = abs(diff.mean) >= diff.mean_cutoff
dim(data[filter_by_diff.mean, ])

# Ahora el filtro de p-value
filter_by_pvalue = pvalue <= pvalue_cutoff
dim(data[filter_by_pvalue, ])

# Ahora las combinamos. ¿Cuántos genes cumplen los dos criterios? 
# Encontramos 426 genes diferencialmente expresados
filter_combined = filter_by_diff.mean & filter_by_pvalue
filtered = data[filter_combined,]
dim(filtered)
head(filtered)

# Ahora generamos otro volcano plot con los genes seleccionados marcados en rojo
plot(diff.mean, -log10(pvalue), main = "GSE5583 - Volcano #2")
points (diff.mean[filter_combined], -log10(pvalue[filter_combined]),col = "red")

# Ahora vamos a marcar los que estarían sobreexpresados (rojo) y reprimidos (azul). ¿Por qué parece que están al revés?
# Al haber hecho una resta de las medias donde los knockout son los genes que deberían estar sorbeexpresados, estos quedan con signo negativo y por eso se muestran a la izquierda de la gráfica
plot(diff.mean, -log10(pvalue), main = "GSE5583 - Volcano #3")
points (diff.mean[filter_combined & diff.mean < 0],
	-log10(pvalue[filter_combined & diff.mean < 0]), col = "red")
points (diff.mean[filter_combined & diff.mean > 0],
	-log10(pvalue[filter_combined & diff.mean > 0]), col = "blue")


# Ahora vamos a generar un mapa. Para ello primero tenemos que hacer un cluster de las columnas y los genes 
# ¿Qué es cada parámetro que hemos usado dentro de la función heatmap?
# A ver: rowv: para las filas del heatmap, que se hacen con los datos filtrados organizados jerárquicamente de nuestro clust; colv:lo mismo que el anterior pero para columnas
# De la parte de abajo: cexCol: para el tamaño de la celda o el texto que aparece en el mapa; labRow: para que no aparezca el nombre de cada gen etiquetado
# ¿Eres capaz de cambiar los colores del heatmap? Pista: usar el argumento col y hcl.colors
rowv = as.dendrogram(hclust(as.dist(1-cor(t(filtered)))))
colv = as.dendrogram(hclust(as.dist(1-cor(filtered))))
heatmap(filtered, Rowv=rowv, Colv=colv, cexCol=0.7,labRow=FALSE)

heatmap(filtered)


# Ahora vamos a crear un heatmap más chulo. Para ello necesitamos dos paquetes: gplots y RcolorBrewer
#if (!requireNamespace("BiocManager"))
#    install.packages("BiocManager")
#BiocManager::install(c("gplots","RColorBrewer"))
install.packages("gplots")		
install.packages("RColorBrewer")	

library(gplots)
library(RColorBrewer)

# Hacemos nuestro heatmap
heatmap.2(filtered, Rowv=rowv, Colv=colv, cexCol=0.7,
	col = rev(redblue(256)), scale = "row")

# Lo guardamos en un archivo PDF
pdf ("GSE5583_DE_Heatmap.pdf")
heatmap.2(filtered, Rowv=rowv, Colv=colv, cexCol=0.7,
	col = rev(redblue(256)), scale = "row",labRow=FALSE)
dev.off()
heatmap.2(filtered, Rowv=rowv, Colv=colv, cexCol=0.7,col = redgreen(75), scale = "row",labRow=FALSE)

# Guardamos los genes diferencialmente expresados y filtrados en un fichero
write.table (filtered, "GSE5583_DE.txt", sep = "\t",quote = FALSE)
