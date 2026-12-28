"""Spanish texts of the figures, the reports and the interface.

One entry per English text used with :func:`eprdating.i18n.tr`;
``tests/test_i18n.py`` checks that none is missing and that the ``{fields}``
are the same.
"""

ES: dict[str, str] = {
    # ---- quantities, tissues and components
    "Age": "Edad",
    "Equivalent dose": "Dosis equivalente",
    "Enamel": "Esmalte",
    "Dentine": "Dentina",
    "Cementum": "Cemento",
    "Sediment": "Sedimento",
    "Tooth": "Diente",
    "enamel": "esmalte",
    "dentine": "dentina",
    "cementum": "cemento",
    "alpha": "alfa",
    "beta": "beta",
    "gamma": "gamma",
    "cosmic": "cósmica",
    "total": "total",
    "enamel alpha": "alfa del esmalte",
    "dentine alpha": "alfa de la dentina",
    "cementum alpha": "alfa del cemento",
    "sediment alpha": "alfa del sedimento",
    "enamel beta": "beta del esmalte",
    "dentine beta": "beta de la dentina",
    "cementum beta": "beta del cemento",
    "sediment beta": "beta del sedimento",
    "Enamel U": "U del esmalte",
    "Dentine U": "U de la dentina",
    "Cementum U": "U del cemento",
    "Alpha efficiency k": "Eficiencia alfa k",
    "Enamel water": "Agua del esmalte",
    "Dentine water": "Agua de la dentina",
    "Cementum water": "Agua del cemento",
    "²³⁴U/²³⁸U enamel": "²³⁴U/²³⁸U del esmalte",
    "²³⁴U/²³⁸U dentine": "²³⁴U/²³⁸U de la dentina",
    "²³⁴U/²³⁸U cementum": "²³⁴U/²³⁸U del cemento",
    "²³⁰Th/²³⁴U enamel": "²³⁰Th/²³⁴U del esmalte",
    "²³⁰Th/²³⁴U dentine": "²³⁰Th/²³⁴U de la dentina",
    "²³⁰Th/²³⁴U cementum": "²³⁰Th/²³⁴U del cemento",
    "Radon loss enamel": "Pérdida de radón del esmalte",
    "Radon loss dentine": "Pérdida de radón de la dentina",
    "Radon loss cementum": "Pérdida de radón del cemento",
    "Sediment U": "U del sedimento",
    "Sediment Th": "Th del sedimento",
    "Sediment K": "K del sedimento",
    "Sediment U from ²²⁶Ra": "U del sedimento por el ²²⁶Ra",
    "Sediment water": "Agua del sedimento",
    "Gamma dose rate": "Tasa de dosis gamma",
    "Cosmic dose rate": "Tasa de dosis cósmica",
    "Beta factor, enamel": "Factor beta, esmalte",
    "Beta factor, dentine": "Factor beta, dentina",
    "Beta factor, sediment": "Factor beta, sedimento",
    "Enamel thickness": "Espesor del esmalte",
    "Dentine thickness": "Espesor de la dentina",
    "Cementum thickness": "Espesor del cemento",
    "Removed, outer side": "Retirado, lado externo",
    "Removed, inner side": "Retirado, lado interno",
    "Enamel density": "Densidad del esmalte",
    "Dentine density": "Densidad de la dentina",
    "Cementum density": "Densidad del cemento",
    "Sediment density": "Densidad del sedimento",
    "Radius of the tooth": "Radio del diente",
    "corrected for the curvature of the enamel": "corregida por la curvatura del esmalte",
    "Radius of the tooth (0: plane)": "Radio del diente (0: plano)",
    "radius of curvature of the outer enamel surface; empty for plane layers":
        "radio de curvatura de la superficie externa del esmalte; vacío para capas planas",
    "Dentine mineral": "Mineral de la dentina",
    "Calcite in the sediment": "Calcita del sedimento",
    "Date of a change": "Fecha de un cambio",
    "Date of change {n}": "Fecha del cambio {n}",
    "{name}, value {n} of its history": "{name}, valor {n} de su historia",
    "mean uranium half of today's": "uranio medio, la mitad del actual",
    "mean uranium twice today's": "uranio medio, el doble del actual",
    "today": "hoy",
    "{t} ka ago": "hace {t} ka",
    "changes gradually between those dates": "cambia de forma gradual entre esas fechas",
    # ---- figures
    "Magnetic field (mT)": "Campo magnético (mT)",
    "dχ″/dB (a.u.)": "dχ″/dB (u.a.)",
    "scans": "barridos",
    "average": "promedio",
    "fit": "ajuste",
    "{model} fit": "ajuste {model}",
    "fitted points": "puntos del ajuste",
    "excluded": "excluidos",
    "Added dose ({unit})": "Dosis añadida ({unit})",
    "EPR intensity (a.u.)": "Intensidad EPR (u.a.)",
    "Dose rate ({unit})": "Tasa de dosis ({unit})",
    "Total {total} {unit}": "Total {total} {unit}",
    "{n} others": "otros {n}",
    "Age error from each input ({unit})": "Error de la edad por cada dato ({unit})",
    "All together ±{sigma} {unit}": "En conjunto ±{sigma} {unit}",
    "reference range": "intervalo de referencia",
    "68 % interval": "intervalo del 68 %",
    "median": "mediana",
    "Age ({unit})": "Edad ({unit})",
    "Draws": "Muestras",
    "Energy (keV)": "Energía (keV)",
    "Counts per channel": "Cuentas por canal",
    "Line (keV)": "Línea (keV)",
    "{w} mT around {where}": "{w} mT alrededor de {where}",
    # ---- report
    "ESR dating report": "Reporte de datación ESR",
    "Written with EPRdating {v}": "Elaborado con EPRdating {v}",
    "Mean dose rate": "Tasa de dosis media",
    "Total dose rate": "Tasa de dosis total",
    "Burial time": "Tiempo de enterramiento",
    "Accumulated dose": "Dosis acumulada",
    "no solution": "sin solución",
    "Dose-response model": "Modelo dosis-respuesta",
    "Points in the fit": "Puntos en el ajuste",
    "Mean ± standard deviation": "Media ± desviación estándar",
    "Median": "Mediana",
    "Draws without solution": "Muestras sin solución",
    "U-series age, {tissue}": "Edad por series del U, {tissue}",
    "Lower bound from the U-series": "Cota inferior por series del U",
    "Distribution of the Monte Carlo ages": "Distribución de las edades de Monte Carlo",
    "There is no age with the values given: no uptake or loss of uranium that changes linearly with time reproduces "
    "the U-series ratios and the dose together.":
        "No hay edad con los valores dados: ninguna entrada o pérdida de uranio que cambie linealmente con el tiempo "
        "reproduce a la vez las relaciones de las series del uranio y la dosis.",
    "There is no age with the values given: the dose is reached before the U-series age, {t} ka, the least that the "
    "tooth can have. It may have lost uranium; the US-AU model allows for it.":
        "No hay edad con los valores dados: la dosis se alcanza antes de la edad por series del uranio, {t} ka, la "
        "mínima que puede tener el diente. Puede haber perdido uranio; el modelo US-AU lo tiene en cuenta.",
    "There is no age with the values given: the ²³⁰Th/²³⁴U of a tissue is higher than uptake alone can give. It has "
    "lost uranium; the US-AU model allows for it.":
        "No hay edad con los valores dados: el ²³⁰Th/²³⁴U de un tejido es mayor que el que puede dar la sola entrada "
        "de uranio. Ha perdido uranio; el modelo US-AU lo tiene en cuenta.",
    "Loaded in the form, but it does not have everything of this sample, and the result will not be the same: {names}. "
    "Compute it from code.":
        "Cargada en el formulario, pero este no tiene todo lo de la muestra y el resultado no será el mismo: {names}. "
        "Calcúlala desde código.",
    "some options of the calculation": "algunas opciones del cálculo",
    "the composition of the layers": "la composición de las capas",
    "writing Excel files needs openpyxl (pip install openpyxl); or give a name ending in .csv":
        "escribir archivos de Excel necesita openpyxl (pip install openpyxl); o da un nombre terminado en .csv",
    "{name} is not an Excel workbook (.xlsx)": "{name} no es un libro de Excel (.xlsx)",
    "Age within the errors": "Edad dentro de los errores",
    "Nor is there one within their errors.": "Tampoco la hay dentro de sus errores.",
    "Only {f} of the draws have a solution: the age is conditional on them.":
        "Solo el {f} de las muestras tiene solución: la edad está condicionada a ellas.",
    "Dose-response curve": "Curva dosis-respuesta",
    "Model": "Modelo",
    "Weights": "Pesos",
    "equal": "iguales",
    "The age uses De = {a}, not the value of this fit.": "La edad usa De = {a}, no el valor de este ajuste.",
    "Intensities": "Intensidades",
    "Intensity": "Intensidad",
    "Intensity: {method}; window {lo}–{hi} mT ({w} mT).": "Intensidad: {method}; ventana {lo}–{hi} mT ({w} mT).",
    "least-squares fit of the average signal shape": "ajuste por mínimos cuadrados de la forma promedio de la señal",
    "peak to peak": "pico a pico",
    "T1-B2 amplitude": "amplitud T1-B2",
    "double integral": "doble integral",
    "Aliquot": "Alícuota",
    "Dose (Gy)": "Dosis (Gy)",
    "Mass (mg)": "Masa (mg)",
    "Scans": "Barridos",
    "In the fit": "En el ajuste",
    "yes": "sí",
    "no": "no",
    "U (µg/g)": "U (µg/g)",
    "Water (per dry mass)": "Agua (por masa seca)",
    "Radon loss": "Pérdida de radón",
    "Uptake": "Incorporación del U",
    "early (EU, p = −1)": "temprana (EU, p = −1)",
    "linear (LU, p = 0)": "lineal (LU, p = 0)",
    "at once, {t} ka ago": "de una vez, hace {t} ka",
    "Geometry": "Geometría",
    "Densities (g/cm³)": "Densidades (g/cm³)",
    "U from ²²⁶Ra": "U por el ²²⁶Ra",
    "Content (dry mass)": "Contenido (masa seca)",
    "Activity (dry mass)": "Actividad (masa seca)",
    "Infinite-matrix dose rates (Gy/ka)": "Tasas de dosis en matriz infinita (Gy/ka)",
    "Dry": "Seco",
    "With {w} water": "Con {w} de agua",
    "Gamma spectrometry": "Espectrometría gamma",
    "Sample {name}, {m} g of dry mass, by comparison with reference materials.":
        "Muestra {name}, {m} g de masa seca, por comparación con materiales de referencia.",
    "Content obtained from each gamma line": "Contenido obtenido con cada línea gamma",
    "Line": "Línea",
    "Dose rates": "Tasas de dosis",
    "Mean dose rate of each component": "Tasa de dosis media de cada componente",
    "Mean (Gy/ka)": "Media (Gy/ka)",
    "Share": "Aporte",
    "Gamma and cosmic": "Gamma y cósmica",
    "from the sediment, infinite matrix": "calculada del sedimento, matriz infinita",
    "{x}, given": "{x}, dada",
    "The dose rate was obtained elsewhere and is taken as constant in time.":
        "La tasa de dosis se obtuvo por aparte y se toma como constante en el tiempo.",
    "Conventions of the calculation": "Convenciones del cálculo",
    "Conversion factors": "Factores de conversión",
    "Uranium uptake": "Incorporación del uranio",
    "US-ESR: p of each tissue solved together with the age from its U-series ratios":
        "US-ESR: el p de cada tejido se resuelve junto con la edad a partir de sus razones de series del U",
    "AU-ESR: the uptake rate of each tissue changes linearly with time and can become a loss; n is solved together "
    "with the age from its U-series ratios":
        "AU-ESR: la tasa de incorporación de cada tejido cambia linealmente con el tiempo y puede volverse una "
        "pérdida; n se resuelve junto con la edad a partir de sus razones de series del U",
    "US-ESR, and AU-ESR in the tissues that lost uranium: p or n of each tissue solved together with the age from its "
    "U-series ratios":
        "US-ESR, y AU-ESR en los tejidos que perdieron uranio: el p o el n de cada tejido se resuelve junto con la "
        "edad a partir de sus razones de series del U",
    "CSUS-ESR: uranium taken up at the closed-system U-series age of each tissue":
        "CSUS-ESR: uranio incorporado en la edad de sistema cerrado por series del U de cada tejido",
    "Daughters of uranium": "Descendientes del uranio",
    "grow in after the uptake": "crecen después de la incorporación",
    "taken in secular equilibrium": "tomados en equilibrio secular",
    "activity ratio measured today": "razón de actividades medida hoy",
    "activity ratio of the uranium taken up": "razón de actividades del uranio incorporado",
    "fraction of ²²²Rn escaping the tissue; it removes the dose of its daughters":
        "fracción de ²²²Rn que escapa del tejido; se descuenta la dosis de sus descendientes",
    "Beta attenuation": "Atenuación beta",
    "fixed factors, given": "factores fijos, dados",
    "one-group theory in plane layers, {how}": "teoría de un grupo en capas planas, {how}",
    "one factor per segment of the uranium chain": "un factor por segmento de la cadena del uranio",
    "one factor for the whole uranium chain": "un factor para toda la cadena del uranio",
    "constant": "constante",
    "follows the alpha energy, value at {e} MeV": "sigue la energía alfa, valor a {e} MeV",
    "Alphas crossing the enamel surfaces": "Alfas que cruzan las superficies del esmalte",
    "included": "incluidas",
    "not included": "no incluidas",
    "Water": "Agua",
    "mass of water / mass of dry material": "masa de agua / masa de material seco",
    "Uncertainty": "Incertidumbre",
    "Monte Carlo with {n} draws; every ± is one standard deviation":
        "Monte Carlo con {n} muestras; cada ± es una desviación estándar",
    "Where the uncertainty comes from": "De dónde viene la incertidumbre",
    "Age error from each input": "Error de la edad por cada dato",
    "Input": "Dato",
    "Value": "Valor",
    "Share of the variance": "Parte de la varianza",
    "Given without uncertainty, so not in the age error: {names}.":
        "Datos sin incertidumbre, que no entran en el error de la edad: {names}.",
    "If the uranium of the rock came or went, the age is another one, and that is not in the error: {ages}.":
        "Si el uranio de la roca entró o salió, la edad es otra, y eso no está en el error: {ages}.",
    "The uptake model is a choice, not part of the error: {ages}.":
        "El modelo de incorporación es una elección y no entra en el error: {ages}.",
    "Data needed to recompute the age": "Datos necesarios para recalcular la edad",
    "What a publication should give for its age to be reproducible.":
        "Lo que una publicación debe dar para que su edad sea reproducible.",
    "given": "dado",
    "given without uncertainty": "dado sin incertidumbre",
    "not in this report": "no está en este reporte",
    "does not apply": "no aplica",
    "Equivalent dose De": "Dosis equivalente De",
    "Uranium of each tissue": "Uranio de cada tejido",
    "²³⁴U/²³⁸U and ²³⁰Th/²³⁴U of each tissue": "²³⁴U/²³⁸U y ²³⁰Th/²³⁴U de cada tejido",
    "Initial enamel thickness": "Espesor inicial del esmalte",
    "Thickness removed from each side": "Espesor retirado de cada lado",
    "Geometry of the layers": "Geometría de las capas",
    "Sediment U, Th and K": "U, Th y K del sedimento",
    "Sediment water, per dry mass": "Agua del sedimento, por masa seca",
    "Gamma and cosmic dose rates, separately": "Tasas de dosis gamma y cósmica, por separado",
    "Program, version and conversion factors": "Programa, versión y factores de conversión",
    "Mass of each aliquot": "Masa de cada alícuota",
    "Microwave frequency and power of each spectrum": "Frecuencia y potencia de microondas de cada espectro",
    "Scans of each spectrum": "Barridos de cada espectro",
    "Intensity window and method": "Ventana y método de la intensidad",
    "Mass, frequency, power, scans and intensity window of the EPR measurement":
        "Masa, frecuencia, potencia, barridos y ventana de la medida EPR",
    "Notes": "Notas",
    "To repeat the calculation": "Para repetir el cálculo",
    "This file holds every input. With the package installed (pip install eprdating):":
        "Este archivo guarda todos los datos de entrada. Con el paquete instalado (pip install eprdating):",
    "1/I² (same relative error)": "1/I² (igual error relativo)",
    "measured errors": "errores medidos",
    "Relative scatter about the curve": "Dispersión relativa respecto a la curva",
    # ---- interface: first screen and navigation
    "documentation": "documentación",
    "What do you need to compute?": "¿Qué necesitas calcular?",
    "Choose one: only what it needs will be asked. You can change it later without losing what you have typed.":
        "Elige una opción: solo se te pedirá lo que esa opción necesita. Puedes cambiarla después sin perder lo que "
        "hayas escrito.",
    "Only the equivalent dose": "Solo la dosis equivalente",
    "From the EPR spectra of the dose series to De.":
        "De los espectros EPR de la serie de dosis a la De, la dosis acumulada en el esmalte.",
    "Only the sediment": "Solo el sedimento",
    "U, Th and K from HPGe spectra, and their dose rates.":
        "U, Th y K a partir de espectros HPGe, y sus tasas de dosis.",
    "Only the dose rate": "Solo la tasa de dosis",
    "Of a tooth in its sediment, without De.": "De un diente en su sedimento, sin necesidad de la De.",
    "The age, with data I already have": "La edad, con datos que ya tengo",
    "Type De and the contents (µg/g or Bq/kg), or the total dose rate.":
        "Escribe la De y los contenidos (µg/g o Bq/kg), o la tasa de dosis total.",
    "Everything, from the spectra": "Todo, desde los espectros",
    "EPR and gamma spectra, dose rate and age.": "Espectros EPR y gamma, tasa de dosis y edad.",
    "Choose another calculation": "Elegir otro cálculo",
    "Next: the sediment": "Siguiente: el sedimento",
    "Next: the age": "Siguiente: la edad",
    "Use this De for an age": "Usar esta De para una edad",
    "Use this sediment for an age": "Usar este sedimento para una edad",
    # ---- interface: common pieces
    "Working…": "Calculando…",
    "Advanced options": "Opciones avanzadas",
    "Upload spectra": "Subir espectros",
    "or the path of a folder": "o la ruta de una carpeta",
    "Load folder": "Cargar carpeta",
    "There is no folder {path}": "No existe la carpeta {path}",
    "In Colab you can also drop the files in the Files panel (left) or mount Google Drive, and load the folder "
    "(e.g. /content).":
        "En Colab también puedes soltar los archivos en el panel Archivos (a la izquierda) o montar Google Drive, y "
        "cargar la carpeta (por ejemplo, /content).",
    "Report and downloads": "Reporte y descargas",
    "One file with the inputs, conventions, figures and results. It opens in the browser, prints to PDF and can be "
    "loaded back.":
        "Un solo archivo con los datos, las convenciones, las figuras y los resultados. Se abre en el navegador, se "
        "imprime a PDF y se puede volver a cargar.",
    "Create report": "Crear reporte",
    "Report": "Reporte",
    "Settings (JSON)": "Configuración (JSON)",
    "Sample": "Muestra",
    "Site": "Sitio",
    "Laboratory": "Laboratorio",
    "Analyst": "Analista",
    # ---- interface: equivalent dose
    "EPR spectra": "Espectros EPR",
    "Bruker (.DSC + .DTA, .spc + .par), JEOL, Freiberg MS5000 (.xml), .dat + .par, text or CSV. Give the added dose "
    "of each file; files of the same aliquot get the same label and are averaged.":
        "Bruker (.DSC + .DTA, .spc + .par), JEOL, Freiberg MS5000 (.xml), .dat + .par, texto o CSV. Escribe la dosis "
        "añadida de cada archivo; los archivos de una misma alícuota llevan la misma etiqueta y se promedian.",
    "Group repeats by dose": "Agrupar repeticiones por dosis",
    "Give the same aliquot label to files with the same dose":
        "Da la misma etiqueta de alícuota a los archivos con la misma dosis",
    "File": "Archivo",
    "points · scans · GHz · mW": "puntos · barridos · GHz · mW",
    "{n} spectra loaded.": "{n} espectros cargados.",
    "Not read: {files}": "No se leyeron: {files}",
    "Window width": "Ancho de la ventana",
    "Centre of the window": "Centro de la ventana",
    "Template (average shape)": "Plantilla (forma promedio)",
    "Peak to peak": "Pico a pico",
    "T1-B2": "T1-B2",
    "Double integral": "Doble integral",
    "Spectra averaged for the template (the strongest)": "Espectros promediados para la plantilla (los más intensos)",
    "Shift search": "Búsqueda del corrimiento",
    "Reference power (0: the first one)": "Potencia de referencia (0: la primera)",
    "Frequency for files without one": "Frecuencia para archivos que no la traen",
    "Sweep kept on each side of the centre (0: all)": "Barrido conservado a cada lado del centro (0: todo)",
    "Compute intensities": "Calcular intensidades",
    "{n} aliquots, window {window}.": "{n} alícuotas, ventana {window}.",
    "{name} was measured with another sweep and no aliquot links the two; its intensity may be on another scale.":
        "{name} se midió con otro barrido y ninguna alícuota une los dos; su intensidad puede estar en otra escala.",
    "{name} put on the main sweep with the factor {k} from {others}.":
        "{name} se llevó a la escala del barrido principal con el factor {k}, obtenido de {others}.",
    "With this intensity method that factor is poorly determined, so {name} carries little weight.":
        "Con este método de intensidad ese factor queda mal determinado, así que {name} pesa poco.",
    "{name}: no dose given": "{name}: falta la dosis",
    "{name}: the dose {x!r} is not a number": "{name}: la dosis {x!r} no es un número",
    "Aliquot {name} has files with different doses": "La alícuota {name} tiene archivos con dosis distintas",
    "Aliquot {name} mixes sweeps that cannot be related": "La alícuota {name} mezcla barridos que no se pueden relacionar",
    "{name} has no microwave frequency: give it in the advanced options":
        "{name} no trae la frecuencia de microondas: escríbela en las opciones avanzadas",
    "Load at least two aliquots with their doses": "Carga al menos dos alícuotas con sus dosis",
    "Give the mass of every aliquot or of none; missing: {names}":
        "Escribe la masa de todas las alícuotas o de ninguna; faltan: {names}",
    "The sweep beside the {w} mT window is too short to measure the noise, which gives the errors: use a window of {x} "
    "mT or less.":
        "El barrido a los lados de la ventana de {w} mT es muy corto para medir el ruido, del que salen los errores: "
        "usa una ventana de {x} mT o menos.",
    "Repeats": "Repeticiones",
    "Untick a point to leave it out of the fit. ⚠ p_noise ≥ 0.01: the signal is not clearly above the noise; leaving "
    "such points out biases De upwards, so keep them unless the measurement failed.":
        "Desmarca un punto para dejarlo fuera del ajuste. ⚠ p_noise ≥ 0.01: la señal no sobresale con claridad del "
        "ruido; quitar esos puntos sesga la De hacia arriba, así que consérvalos salvo que la medida haya fallado.",
    "Spectra in the intensity window": "Espectros en la ventana de intensidad",
    "linear": "lineal",
    "saturating exponential": "exponencial saturante",
    "exponential plus linear": "exponencial más lineal",
    "double saturating exponential": "doble exponencial saturante",
    "Weights of the points": "Pesos de los puntos",
    "Maximum dose (0: all)": "Dosis máxima (0: todas)",
    "Allow De < 0 (shows where the data extrapolate)": "Permitir De < 0 (muestra a dónde extrapolan los datos)",
    "Fit": "Ajustar",
    "Compute the intensities first": "Calcula primero las intensidades",
    "At least three points are needed for the fit": "El ajuste necesita al menos tres puntos",
    "{n} points": "{n} puntos",
    "(equal weights)": "(pesos iguales)",
    "Points": "Puntos",
    "The same De with the four intensity methods": "La misma De con los cuatro métodos de intensidad",
    "Same files, window, ticked points and model.": "Con los mismos archivos, ventana, puntos marcados y modelo.",
    "Compare methods": "Comparar métodos",
    "The methods agree within the errors. Largest difference: {a} and {b}, {d} {unit}, with a joint error of "
    "{e} {unit}.":
        "Los métodos coinciden dentro de los errores. Mayor diferencia: {a} y {b}, {d} {unit}, con un error conjunto "
        "de {e} {unit}.",
    "{a} and {b} differ by {d} {unit}, more than their joint error of {e} {unit} explains: look for noise bias, "
    "baseline problems or other signals in the window.":
        "{a} y {b} difieren en {d} {unit}, más de lo que explica su error conjunto de {e} {unit}: revisa el sesgo por ruido, "
        "la línea base u otras señales en la ventana.",
    "Intensities (CSV)": "Intensidades (CSV)",
    "Methods (CSV)": "Métodos (CSV)",
    # ---- interface: sediment
    "Gamma spectra of the sediment": "Espectros gamma del sedimento",
    "ORTEC (.Spe, .Chn), N42 and text with a header; Canberra .cnf, ORTEC .spc and IEC need the optional package "
    "becquerel. Every spectrum is calibrated on its own natural lines.":
        "ORTEC (.Spe, .Chn), N42 y texto con encabezado; Canberra .cnf, ORTEC .spc e IEC necesitan el paquete opcional "
        "becquerel. Cada espectro se calibra con sus propias líneas naturales.",
    "Live time of files that do not give it": "Tiempo vivo de los archivos que no lo traen",
    "What each file is": "Qué es cada archivo",
    "The contents come from comparing the sample with three reference materials measured in the same geometry (IAEA "
    "RGU-1, RGTh-1 and RGK-1).":
        "Los contenidos salen de comparar la muestra con tres materiales de referencia medidos en la misma geometría "
        "(IAEA RGU-1, RGTh-1 y RGK-1).",
    "(none)": "(ninguno)",
    "Background": "Fondo",
    "Uranium reference (RGU-1)": "Referencia de uranio (RGU-1)",
    "Thorium reference (RGTh-1)": "Referencia de torio (RGTh-1)",
    "Potassium reference (RGK-1)": "Referencia de potasio (RGK-1)",
    "Dry mass of the sample": "Masa seca de la muestra",
    "Mass of each reference": "Masa de cada referencia",
    "Water (water mass / dry mass)": "Agua (masa de agua / masa seca)",
    "Uranium chain in equilibrium (U from the daughters of ²²⁶Ra)":
        "Cadena del uranio en equilibrio (U por los descendientes del ²²⁶Ra)",
    "Certified contents of the references": "Contenidos certificados de las referencias",
    "U of the RGU-1": "U del RGU-1",
    "Th of the RGTh-1": "Th del RGTh-1",
    "K of the RGK-1": "K del RGK-1",
    "Analyse": "Analizar",
    "{n} files loaded; check below what each one is.": "{n} archivos cargados; revisa abajo qué es cada uno.",
    "Choose the spectrum of the sample": "Elige el espectro de la muestra",
    "Choose at least one reference spectrum": "Elige al menos un espectro de referencia",
    "Analyse the spectra first": "Analiza primero los espectros",
    "Contents and dose rates": "Contenidos y tasas de dosis",
    "Lines (text)": "Líneas (texto)",
    # ---- interface: dose rate and age
    "Dose rate": "Tasa de dosis",
    "From the tooth and the sediment": "Desde el diente y el sedimento",
    "I already have the total dose rate": "Ya tengo la tasa de dosis total",
    "Open a saved sample or report": "Abrir una muestra o un reporte guardado",
    "Sample loaded in the form.": "Muestra cargada en el formulario.",
    "The file does not hold a tooth": "El archivo no contiene un diente",
    "This sample uses options that the form does not have (periods in the past, fixed beta factors…); compute it from "
    "code":
        "Esta muestra usa opciones que el formulario no tiene (períodos en el pasado, factores beta fijos…); calcúlala "
        "desde código",
    "It is filled in after a fit in the EPR step, or type the value you have.":
        "Se llena sola después de un ajuste en el paso EPR; si ya la tienes, escríbela.",
    "Total dose rate to the enamel, already corrected for water and attenuation. It is taken as constant in time.":
        "Tasa de dosis total en el esmalte, ya corregida por agua y atenuación. Se toma como constante en el tiempo.",
    "Uptake in the enamel": "Incorporación en el esmalte",
    "Uptake in the dentine": "Incorporación en la dentina",
    "Uptake in the cementum": "Incorporación en el cemento",
    "assumed (early, linear or p)": "supuesta (temprana, lineal o p)",
    "US-ESR, from U-series ratios": "US-ESR, con razones de series del U",
    "US-ESR, and AU-ESR in tissues that lost uranium": "US-ESR, y AU-ESR en tejidos que perdieron uranio",
    "AU-ESR in every tissue": "AU-ESR en todos los tejidos",
    "uranium leaving since {t} ka after burial": "el uranio sale desde {t} ka después del enterramiento",
    "CSUS-ESR, from U-series ratios": "CSUS-ESR, con razones de series del U",
    "other: give p": "otra: escribir p",
    "k with the alpha energy": "k con la energía alfa",
    "follows the alpha energy": "sigue la energía alfa",
    "Beta attenuation per segment of the uranium chain (as ROSY; untick for a single factor, as DATA)":
        "Atenuación beta por segmento de la cadena del uranio (como ROSY; desmárcala para un solo factor, como DATA)",
    "Alphas crossing the enamel surfaces (as ROSY; matters when little is removed)":
        "Alfas que cruzan las superficies del esmalte (como ROSY; importa cuando se retira poco)",
    "Cementum on the outer side of the enamel, if there is any:": "Cemento en el lado externo del esmalte, si lo hay:",
    "Contents per dry mass, from the gamma step or from a study you already have. If only ²²⁶Ra was measured, leave U "
    "at 0.":
        "Contenidos por masa seca, del paso gamma o de un estudio NORM que ya tengas. Si solo se midió el ²²⁶Ra, deja "
        "el U en 0.",
    "U (²³⁸U)": "U (²³⁸U)",
    "Th (²³²Th)": "Th (²³²Th)",
    "K (⁴⁰K)": "K (⁴⁰K)",
    "²²⁶Ra, if measured apart (0: equilibrium)": "²²⁶Ra, si se midió aparte (0: equilibrio)",
    "from the sediment": "calculada del sedimento",
    "measured in situ": "medida in situ",
    "Gamma dose rate in situ": "Tasa de dosis gamma in situ",
    "from depth and site": "por profundidad y sitio",
    "known value": "valor conocido",
    "Depth": "Profundidad",
    "Density of the overburden": "Densidad del material encima",
    "Latitude": "Latitud",
    "Longitude": "Longitud",
    "Altitude": "Altitud",
    "Result": "Resultado",
    "Burial time to consider": "Tiempo de enterramiento a considerar",
    "Monte Carlo draws (0: none)": "Muestras de Monte Carlo (0: ninguna)",
    "Compute": "Calcular",
    "Dose in {t} ka": "Dosis en {t} ka",
    "Interval": "Intervalo",
    "Monte Carlo": "Monte Carlo",
    "Give a positive De": "Escribe una De positiva",
    "Give a positive dose rate": "Escribe una tasa de dosis positiva",
    "Give a positive burial time": "Escribe un tiempo de enterramiento positivo",
    "Give the gamma dose rate measured in situ": "Escribe la tasa de dosis gamma medida in situ",
    "Give the thickness of the cementum": "Escribe el espesor del cemento",
    "Give the ²³⁰Th/²³⁴U ratio of every tissue with uranium": "Escribe la razón ²³⁰Th/²³⁴U de cada tejido con uranio",
    "US-ESR needs a tissue with uranium": "US-ESR necesita un tejido con uranio",
    "Compute the result first": "Calcula primero el resultado",
    # ---- clays
    "Clay": "Arcilla",
    "alpha, uranium": "alfa, uranio",
    "alpha, thorium": "alfa, torio",
    "Clay fraction": "Fracción de arcilla",
    "Quartz fraction": "Fracción de cuarzo",
    "Quartz grain radius": "Radio de los granos de cuarzo",
    "U giving alphas to the clay": "U que da alfas a la arcilla",
    "Th giving alphas to the clay": "Th que da alfas a la arcilla",
    "²²²Rn activity ratio": "Razón de actividad del ²²²Rn",
    "²²⁰Rn activity ratio": "Razón de actividad del ²²⁰Rn",
    "Alpha dose of the clay over that of the rock": "Dosis alfa de la arcilla sobre la de la roca",
    "Alpha dose": "Dosis alfa",
    "whole, the crystals being thinner than the alpha range; quartz grains take it only in their outer {r} µm":
        "completa, porque los cristales son más delgados que el alcance alfa; los granos de cuarzo solo la reciben en "
        "sus {r} µm externos",
    "Decay of the parents": "Decaimiento de los padres",
    "taken into account": "tenido en cuenta",
    "not taken into account": "no tenido en cuenta",
    "Uranium and thorium": "Uranio y torio",
    "contents that follow the history given, daughters in equilibrium except radon":
        "contenidos según la historia indicada, hijos en equilibrio salvo el radón",
    "Uranium in the rock": "Uranio en la roca",
    "from the start": "desde el principio",
    "entered steadily": "entró de forma constante",
    "Water before the change": "Agua antes del cambio",
    "Date of the change (0: none)": "Fecha del cambio (0: ninguno)",
    "It changed little by little from that date to today": "Cambió poco a poco desde esa fecha hasta hoy",
    "The water was different in the past": "El agua fue distinta en el pasado",
    "contents constant in time, daughters in equilibrium except radon":
        "contenidos constantes en el tiempo, hijos en equilibrio salvo el radón",
    "U, Th and K of the rock": "U, Th y K de la roca",
    "Water, per dry mass": "Agua, por masa seca",
    "Quartz: fraction and grain radius": "Cuarzo: fracción y radio de los granos",
    "Uranium and thorium inside coarse minerals": "Uranio y torio dentro de minerales gruesos",
    "Radon in equilibrium or not": "Radón en equilibrio o no",
    "Calibration of the added doses": "Calibración de las dosis añadidas",
    "Common error": "Error común",
    # ---- several samples and joint age
    "Ages": "Edades",
    "Ages of several samples": "Edades de varias muestras",
    "Samples dated": "Muestras datadas",
    "Level": "Nivel",
    "Main source of error": "Principal fuente de error",
    "Errors of the first order, from the error budget of each sample.":
        "Errores de primer orden, tomados del balance de errores de cada muestra.",
    "Monte Carlo errors.": "Errores por Monte Carlo.",
    "Joint age": "Edad conjunta",
    "Joint age, {level}": "Edad conjunta, {level}",
    "Joint age {age} {unit}": "Edad conjunta {age} {unit}",
    "Error from each sample's own inputs": "Error de los datos propios de cada muestra",
    "Error from the shared inputs": "Error de los datos compartidos",
    "Shared inputs": "Datos compartidos",
    "{chi2}, {dof} d.o.f., p = {p}": "{chi2}, {dof} g. l., p = {p}",
    "Weight": "Peso",
    "Distance from the others": "Distancia a las demás",
    "The ages scatter more than their own errors explain. An extra scatter of {x} {unit} was added to each one; check "
    "that the samples are of the same age.":
        "Las edades se dispersan más de lo que explican sus propios errores. Se añadió una dispersión extra de {x} "
        "{unit} a cada una; revisa que las muestras sean de la misma edad.",
    # ---- plan of the measurement
    "Intensity (natural = 1)": "Intensidad (natural = 1)",
    "Expected error of De: {p} %": "Error esperado de De: {p} %",
    "Dose ({unit})": "Dosis ({unit})",
    "Age change for +1σ ({unit})": "Cambio de la edad con +1σ ({unit})",
    "Halving the uncertainty of {name} would take the age error from {a} to {b} {unit}.":
        "Reducir a la mitad la incertidumbre de {name} llevaría el error de la edad de {a} a {b} {unit}.",
    # ---- tables of samples
    "Columns. The error of a quantity goes in a column with _err after its name.":
        "Columnas. El error de una cantidad va en una columna con _err después de su nombre.",
    "The table is empty": "La tabla está vacía",
    "Unknown columns: {names}": "Columnas desconocidas: {names}",
    "The table needs a column called sample": "La tabla necesita una columna llamada sample",
    "There are repeated columns in the table": "Hay columnas repetidas en la tabla",
    "with depth_m also give {names}": "con depth_m da también {names}",
    "missing: {names}": "falta: {names}",
    "material: write tooth or clay, not {text}": "material: escribe tooth o clay, no {text}",
    "not for this material: {names}": "no corresponde a este material: {names}",
    "give cosmic, or depth_m with the site": "da cosmic, o depth_m con el sitio",
    "write US, US-AU, AU or CSUS in model to use {names}": "escribe US, US-AU, AU o CSUS en model para usar {names}",
    "model: write US, US-AU, AU or CSUS, not {text}": "model: escribe US, US-AU, AU o CSUS, no {text}",
    "The row of {name} has more cells than columns": "La fila de {name} tiene más celdas que columnas",
    "{column}: write EU, LU or the value of p, not {text}": "{column}: escribe EU, LU o el valor de p, no {text}",
    "give {a} or {b}, not both": "da {a} o {b}, no ambos",
    "{column}: {text} is not a number": "{column}: {text} no es un número",
    "did you mean {name}?": "¿quisiste decir {name}?",
    "name of the sample": "nombre de la muestra",
    "samples of the same level have the same text": "las muestras del mismo nivel llevan el mismo texto",
    "tooth (default) or clay": "tooth (diente, por defecto) o clay (arcilla)",
    "equivalent dose": "dosis equivalente",
    "total dose rate, if it is already known": "tasa de dosis total, si ya se conoce",
    "U of the sediment": "U del sedimento",
    "Th of the sediment": "Th del sedimento",
    "K of the sediment": "K del sedimento",
    "U from 226Ra, if measured apart": "U por el 226Ra, si se midió aparte",
    "238U of the sediment, instead of sed_U": "238U del sedimento, en lugar de sed_U",
    "226Ra of the sediment": "226Ra del sedimento",
    "232Th of the sediment, instead of sed_Th": "232Th del sedimento, en lugar de sed_Th",
    "40K of the sediment, instead of sed_K": "40K del sedimento, en lugar de sed_K",
    "water of the sediment, mass of water / dry mass": "agua del sedimento, masa de agua / masa seca",
    "water of the sediment before past_water_date, if it was different":
        "agua del sedimento antes de past_water_date, si fue distinta",
    "when the water changed, before present": "cuándo cambió el agua, antes del presente",
    "yes if the water changed little by little from that date to today":
        "yes (o sí) si el agua cambió poco a poco desde esa fecha hasta hoy",
    "{column}: write yes or no, not {text}": "{column}: escribe yes o no, no {text}",
    "mass fraction of mineral in the dentine (0.7 by default)":
        "fracción en masa de mineral en la dentina (0.7 por defecto)",
    "mass fraction of calcite in the dry sediment": "fracción en masa de calcita en el sedimento seco",
    "clays: how the U entered: EU (there since the start, default), LU (steadily) or p":
        "arcillas: cómo entró el U: EU (desde el principio, por defecto), LU (de forma constante) o p",
    "gamma dose rate measured in situ": "tasa de dosis gamma medida en el sitio",
    "cosmic dose rate, instead of the depth and the site":
        "tasa de dosis cósmica, en lugar de la profundidad y el sitio",
    "depth": "profundidad",
    "density of the overburden": "densidad del terreno por encima",
    "latitude": "latitud",
    "longitude": "longitud",
    "altitude": "altitud",
    "alpha efficiency": "eficiencia alfa",
    "U of the enamel": "U del esmalte",
    "U of the dentine": "U de la dentina",
    "U of the cementum": "U del cemento",
    "initial enamel thickness": "espesor inicial del esmalte",
    "dentine thickness": "espesor de la dentina",
    "cementum thickness": "espesor del cemento",
    "enamel removed from the outer side": "esmalte retirado del lado externo",
    "enamel removed from the inner side": "esmalte retirado del lado interno",
    "water of the enamel": "agua del esmalte",
    "water of the dentine": "agua de la dentina",
    "water of the cementum": "agua del cemento",
    "EU, LU or the value of p": "EU, LU o el valor de p",
    "beta attenuation: one-group (default) or geant4": "atenuación beta: one-group (por defecto) o geant4",
    "beta_transport: write one-group or geant4, not {text}": "beta_transport: escribe one-group o geant4, no {text}",
    "US, US-AU, AU or CSUS to obtain the uptake from the U-series ratios":
        "US, US-AU, AU o CSUS para obtener la incorporación de las razones de series de U",
    "234U/238U of the enamel": "234U/238U del esmalte",
    "234U/238U of the dentine": "234U/238U de la dentina",
    "234U/238U of the cementum": "234U/238U del cemento",
    "230Th/234U of the enamel": "230Th/234U del esmalte",
    "230Th/234U of the dentine": "230Th/234U de la dentina",
    "230Th/234U of the cementum": "230Th/234U del cemento",
    "radon loss of the enamel, 0 to 1": "pérdida de radón del esmalte, de 0 a 1",
    "radon loss of the dentine, 0 to 1": "pérdida de radón de la dentina, de 0 a 1",
    "radon loss of the cementum, 0 to 1": "pérdida de radón del cemento, de 0 a 1",
    "clays: mass fraction of quartz": "arcillas: fracción en masa de cuarzo",
    "clays: mean radius of the quartz grains": "arcillas: radio medio de los granos de cuarzo",
    "clays: mass fraction of clay": "arcillas: fracción en masa de arcilla",
    "clays: fraction of the U whose alphas reach the clay":
        "arcillas: fracción del U cuyas alfas llegan a la arcilla",
    "clays: fraction of the Th whose alphas reach the clay":
        "arcillas: fracción del Th cuyas alfas llegan a la arcilla",
    "clays: 222Rn activity over its parent's": "arcillas: actividad del 222Rn sobre la de su padre",
    "clays: 220Rn activity over its parent's": "arcillas: actividad del 220Rn sobre la de su padre",
    "set of conversion factors": "conjunto de factores de conversión",
    "reading Excel files needs openpyxl (pip install openpyxl); or save the table as CSV":
        "para leer archivos de Excel hace falta openpyxl (pip install openpyxl); o guarda la tabla como CSV",
    # ---- beta attenuation
    "curves simulated with Geant4, plane layers, {how}": "curvas simuladas con Geant4, capas planas, {how}",
    "one-group theory (as ROSY)": "teoría de un grupo (como ROSY)",
    "simulated with Geant4": "simulada con Geant4",
    # ---- interface: clays
    "ESR dating of tooth enamel and clays": "Datación ESR de esmalte dental y arcillas",
    "The age of a clay": "La edad de una arcilla",
    "Kaolinite and others: alpha dose of the rock, ages in Ma.":
        "Caolinita y otras: dosis alfa de la roca, edades en Ma.",
    "Use this De for the age of a clay": "Usar esta De para la edad de una arcilla",
    "Added doses in": "Dosis añadidas en",
    "Other minerals": "Otros minerales",
    "Decay of U, Th and K since the clay formed (matters beyond some tens of Ma)":
        "Decaimiento de U, Th y K desde que se formó la arcilla (importa a partir de algunas decenas de Ma)",
    "Rock around the clay": "Roca que rodea la arcilla",
    "Grains and radon": "Granos y radón",
    "Give the mean radius of the quartz grains": "Escribe el radio medio de los granos de cuarzo",
    "Quartz and other minerals must add up to less than 1": "El cuarzo y los otros minerales deben sumar menos de 1",
    "The file does not hold a clay": "El archivo no contiene una arcilla",
    "In kaolinite it is measured on the A-centre (g = 2.049 and 2.002), usually with aliquots irradiated with He⁺ "
    "ions. It is filled in after a fit in kGy, or type the value you have.":
        "En la caolinita se mide sobre el centro A (g = 2.049 y 2.002), por lo general con alícuotas irradiadas con "
        "iones He⁺. Se llena sola después de un ajuste en kGy, o escribe el valor que tienes.",
    "Contents of the whole rock, per dry mass.": "Contenidos de toda la roca, por masa seca.",
    "The clay takes the whole alpha dose of the rock, some nine tenths of the total. Quartz grains concentrate it in "
    "the clay; U and Th inside coarse minerals (zircon) and radon that escapes reduce it.":
        "La arcilla recibe toda la dosis alfa de la roca, unas nueve décimas partes del total. Los granos de cuarzo la "
        "concentran en la arcilla; el U y el Th dentro de minerales gruesos (circón) y el radón que escapa la reducen.",
    "k is 1 when the aliquots are irradiated with He⁺. Leave gamma at 0 to calculate it from the rock.":
        "k es 1 cuando las alícuotas se irradian con He⁺. Deja gamma en 0 para calcularla a partir de la roca.",
    "The linear part does not improve the fit (F-test, p = {p}): SSE is enough.":
        "La parte lineal no mejora el ajuste (prueba F, p = {p}): basta con SSE.",
    "The linear part improves the fit (F-test, p = {p}): EXPLIN is justified.":
        "La parte lineal mejora el ajuste (prueba F, p = {p}): EXPLIN está justificado.",
    # ---- interface: several samples
    "Several samples at once": "Varias muestras a la vez",
    "From a table filled in with a spreadsheet, with the joint age of each level.":
        "Desde una tabla llenada en una hoja de cálculo, con la edad conjunta de cada nivel.",
    "Table of samples": "Tabla de muestras",
    "One row per sample. Download the table, fill it in with a spreadsheet, save it as CSV or Excel and upload it "
    "here. The error of a quantity goes in the column that ends in _err; columns you do not need can be deleted, and "
    "the lines that start with # explain each one.":
        "Una fila por muestra. Descarga la tabla, llénala en una hoja de cálculo, guárdala como CSV o Excel y súbela "
        "aquí. El error de una cantidad va en la columna que termina en _err; las columnas que no necesites se pueden "
        "borrar, y las líneas que empiezan con # explican cada una.",
    "Samples": "Muestras",
    "teeth": "dientes",
    "clays": "arcillas",
    "teeth and clays": "dientes y arcillas",
    "Separator": "Separador",
    "comma, with decimal point": "coma, con punto decimal",
    "semicolon, with decimal comma": "punto y coma, con coma decimal",
    "Table to fill in (CSV)": "Tabla para llenar (CSV)",
    "Upload the table": "Subir la tabla",
    "Upload a table first": "Primero sube una tabla",
    "Monte Carlo draws (0: first-order errors, faster)":
        "Muestras de Monte Carlo (0: errores de primer orden, más rápido)",
    "Joint age of the samples of the same level": "Edad conjunta de las muestras del mismo nivel",
    "Error of the source calibration, common to all": "Error de la calibración de la fuente, común a todas",
    "{name}: {n} samples.": "{name}: {n} muestras.",
    "{i} of {n}: {name}": "{i} de {n}: {name}",
    "Not dated: {names}. The others are not affected; correct those rows and upload the table again.":
        "Sin datar: {names}. Las demás no se ven afectadas; corrige esas filas y sube la tabla otra vez.",
    "Ages (CSV)": "Edades (CSV)",
    "Samples with the same text in the column level. What they share (sediment, water, cosmic rays, alpha efficiency) "
    "moves all the ages together, so that part of the error does not fall with the number of samples.":
        "Muestras con el mismo texto en la columna level. Lo que comparten (sedimento, agua, rayos cósmicos, eficiencia "
        "alfa) mueve todas las edades a la vez, así que esa parte del error no baja con el número de muestras.",
    # ---- interface: plan of a series
    "Plan a dose series": "Planear una serie de dosis",
    "Which doses to give, and the error of De to expect.": "Qué dosis dar y qué error de De esperar.",
    "What is known beforehand": "Lo que se sabe de antemano",
    "De does not have to be known: give a rough value and how far off it may be. D0 comes from earlier series of the "
    "same material (in tooth enamel, some hundreds to a few thousand Gy).":
        "No hace falta conocer la De: escribe un valor aproximado y cuánto puede alejarse de él. D0 sale de series "
        "anteriores del mismo material (en esmalte dental, de unos cientos a unos miles de Gy).",
    "Expected De": "De esperada",
    "Saturation dose D0": "Dosis de saturación D0",
    "Slope of the linear part over the initial one": "Pendiente de la parte lineal sobre la inicial",
    "Take them from the fit already made": "Tomarlos del ajuste ya hecho",
    "De, D0, scatter and noise taken from the fit. The noise is that of the scans it was measured with, so here one "
    "scan stands for all of them.":
        "De, D0, dispersión y ruido tomados del ajuste. El ruido es el de los barridos con que se midió, así que aquí "
        "un barrido los representa a todos.",
    "There is no fit yet": "Todavía no hay un ajuste",
    "There is no plan for the model of that fit": "No hay plan para el modelo de ese ajuste",
    "What you can measure": "Lo que puedes medir",
    "Aliquots": "Alícuotas",
    "Aliquots, the natural ones included": "Alícuotas, incluidas las naturales",
    "Scatter between aliquots": "Dispersión entre alícuotas",
    "Noise of the natural with one scan": "Ruido de la natural con un barrido",
    "Scans per spectrum": "Barridos por espectro",
    "Maximum dose (0: no limit)": "Dosis máxima (0: sin límite)",
    "The scatter comes from the mass, the filling of the tube and the dose given, and more scans do not reduce it. "
    "The noise is that of the signal of the natural aliquot: 5 % is a signal-to-noise ratio of 20.":
        "La dispersión viene de la masa, del llenado del tubo y de la dosis dada, y más barridos no la reducen. El "
        "ruido es el de la señal de la alícuota natural: 5 % es una relación señal-ruido de 20.",
    "Series": "Serie",
    "Plan the series": "Planear la serie",
    "Give the saturation dose D0": "Escribe la dosis de saturación D0",
    "Give the scatter between aliquots or the noise": "Escribe la dispersión entre alícuotas o el ruido",
    "More aliquots are needed for this model": "Este modelo necesita más alícuotas",
    "Expected error of De": "Error esperado de De",
    "Largest dose": "Dosis más alta",
    "If De were between {a} and {b} {unit}, the error would be {p} % at worst.":
        "Si la De estuviera entre {a} y {b} {unit}, el error sería a lo sumo de {p} %.",
    "The error comes mostly from the scatter between aliquots: more scans would not reduce it. With {n} aliquots it "
    "would be {p} %.":
        "El error viene sobre todo de la dispersión entre alícuotas: más barridos no lo reducirían. Con {n} alícuotas "
        "sería de {p} %.",
    "The error comes mostly from the noise. With {s} scans per spectrum it would be {p} %.":
        "El error viene sobre todo del ruido. Con {s} barridos por espectro sería de {p} %.",
    "Doses (CSV)": "Dosis (CSV)",
    "Compare": "Comparar",
    "Compare with my own doses": "Comparar con mis propias dosis",
    "Added doses separated by commas or spaces, repeated as many times as aliquots; decimals with a point.":
        "Dosis añadidas separadas por comas o espacios, repetidas tantas veces como alícuotas; decimales con punto.",
    "Write only numbers, separated by commas or spaces": "Escribe solo números, separados por comas o espacios",
    "Give at least three added doses": "Escribe al menos tres dosis añadidas",
    "These doses do not fix all the parameters of the model.":
        "Estas dosis no determinan todos los parámetros del modelo.",
    "With your doses: {a} %. With the series above, of {n} aliquots: {b} %.":
        "Con tus dosis: {a} %. Con la serie de arriba, de {n} alícuotas: {b} %.",
}
