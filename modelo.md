Para que se logre entender de forma más clara esta sección, se dividira en 3 partes. En la primera parte, esta todo definido como el sistema los supuestos y ecuaciones y en la segunda parte, se va explicando bien como se llego a utilizar las distintas ecuaciones, el porque de su selección y asi como tambien la explicaación en mayor detalle de los supuestos: en la tercera parte esta la referencia bibliografica.

### Parte 1: Balance de energia y spuestos

### Parte 1: Explicación del desarrollo  y selección mas detalladay ayuda que obtuve de IA y de MIN para ciertas decisiones
Para comenzar, se utilizó la ecuación (67) del formulario de fenomenos de transporte, curso que tambien es dictado por el profesor Felipe Huerta. Como no realice este curso con él, me consegui el formulario con una amiga, porque estaba super completo y tambien, como este formulario estaba basado en el libro de Bird, utilice este libro tambien. 

(En primer lugar, declaro que para saber como escribir en este formato como latex, en algunas partes, como formulas y cosas asi, utilice ayuda de la IA, para darle el formato correcto, esta declaracion se encontrará después tambien en esa parte, de forma más formal y completa)

Esta ecuacion (67) corresponde a la ecuación de conservación de energia en coordenadas cilindricas (r, $\theta$,z), la decidi utilizar debido a que como estoy trabajando con un tanque criogenico clindrico, trabajar en estas coordenadas me pareció lo más apropiado para que calzara tambien con su forma geometrica. Es en base a esto que realice los primeros supuestos para ir simplificando distintos terminos.

$$
\rho \hat{c}_p \left( \frac{\partial T}{\partial t} + v_r \frac{\partial T}{\partial r} + \frac{v_\theta}{r} \frac{\partial T}{\partial \theta} + v_z \frac{\partial T}{\partial z} \right) = k \left[ \frac{1}{r} \frac{\partial}{\partial r} \left( r \frac{\partial T}{\partial r} \right) + \frac{1}{r^2} \frac{\partial^2 T}{\partial \theta^2} + \frac{\partial^2 T}{\partial z^2} \right] + \mu \phi_v
$$

En primer lugar, esta ecuación la estoy considerando para modelar la pared del tanque, es por esta razón que se eliminiria el termino de roce viscoso, porque como la pared en primer lugar, no es un liquido ni es viscosa, no existe esta fricción. En segundo lugar, considero el supuesto de que para cada altura del tanque, la temperatura sera la misma a lo largo del anillo de ese tanque a esa misma altura, por lo que no hay una variación de temperatura con respecto a $\Theta$, por lo que tambien se elimina el termino en donde la temperatura depende de este ángulo. Por ultimo, tambien elimino los terminos de convección de $v_r$, $v_\theta$, $v_z$, debido a que la pared no se mueve.

De esta manera quedaria la ecuacion de la siguiente forma:

$$
\rho c(T) \frac{\partial T}{\partial t} = \frac{1}{r} \frac{\partial}{\partial r} \left( r k(T) \frac{\partial T}{\partial r} \right) + \frac{\partial}{\partial z} \left( k(T) \frac{\partial T}{\partial z} \right)
$$

Gran parte de la modelación de este basado en el paper de ZHu[ESCRIBIR PAPER Y SU CITA], en el cual desarrollan una prueba de precondicionamiento de un tanque criogénico con el método de spray con liquido criogénico. En una primera instancia, habia pensado desarrollar el método de precondicionamiento de llenado por abajo, debido a que habia encontrado el paper de [CITA PAPER] en el cual realizan  la comparación de metodo por arriba, por abajo y por spray, y me parecio que era una buena opción, debido a que entendia mas el procedimiento en como se llevaba a cabo este método. Sin embargo, luego de mi primera reunión con mi supervisor, el me aconsejo que el método de spray, era una buena alternativa a considerar, debido a que también era super utilizada a nivel industrial y me aconsejo que averiguara más al respecto. Es en base a eso que llegue a distintos papers, y llegue al paper de ZHU [CITAR PAPER DE NUEVO], que me permitió entender el método en si y me dio la base para poder llevar a cabo mi modelo como tal.

Como en el paper de Zhu realizaban su estudio en base a un tanque de Aluminio 5083, yo decidí considerar el mismo material para mi tanque de precondicionamiento. También, considere que el tanque sin precondicionamiento se encontraba a temperatura ambiente $Temperatura_tanque= 298,15 K$, que sería la temperatura inicial que tiene la pared antes de que ocurra el precondicionamiento. Otro punto que considere es que el nitrogeno líquido, entra por el spray a su temperatura de ebullición $Temperatura_nitrogenoentrada= 77 K$ a presión atmosferica. 

Tuve una segunda reunión con mi supervisor, en donde le mencione todo esto y yo le dije que estaba un poco complicada en como seguir debido a que como ocurren diversos fenómenos al momento en que empiezan a salir las gotas de nitrogeno liquido, como en la pared y en el tanque como no todas las gotas llegan a la pared, ya que muchas se evaporan antes, entonces tenia la duda de como ir avanzando con mi balance considerando la conducción, los tipos de ebullición, en el fondo tenia la duda de como ir juntando y relacionando todo. Es por eso que Min recomendó la utilización del libro VDI ATLAS [ESCRIBIR BIEN EL LIBRO], me dijo que en ese libro podría encontrar capitulos dedicados a la ebullición y todo lo necesario con las correlaciones necesarias que podrian servirme, es de esta manera que decidí utilizar este libro (He querido decir esta información para declarar que no fue una idea que surgio de mi, sino transparentar que Min me ayudó y me recomendo este libro, ya que en verdad yo no sabia ni de su existencia, gracias Min).

Una vez, que accedí al libro, y me puse a buscar las propiedades del aluminio, en la parte de las propiedades de sólidos, pude darme cuenta primero estas variaban con la temperatura, cosa que yo no habia cosiderado, ya que yo estaba pensando en buscar su calor especifico, conductividad como un valor fijo. Es por esto que cuando vi la tabla del libro y me di cuenta que mostraba las propiedades del aluminio en general a distintas temperaturas como 0°C, 200°C, me di cuenta que primero no habia considerado eso y que no me servian estos datos, así que utilice la IA (ver declaración de IA) para saber si existia otra manera de obtener las propiedades para este rango, me recomendó y me dio el link de la pagina de Nist con estas propiedades y esas utilice.

En base a NISt[CITAR], pude obtener como va cambiando la conductividad térmica y el calor especifico del aluminio 5083, en el rango que me interesa para mi modelo, debido a que con esta ecuación y coficientes, me permite estimar estas propiedades en un rango de 4 K a 300 K, que es bueno debido a que en el modelo que defini, el rango va de 298,15 K a 77 K.

Entonces, la ecuación que se utiliza para estimar estas propiedades es la siguiente:

$$
\log_{10} y = a + b(\log_{10} T) + c(\log_{10} T)^2 + d(\log_{10} T)^3 + e(\log_{10} T)^4 + f(\log_{10} T)^5 + g(\log_{10} T)^6 + h(\log_{10} T)^7 + i(\log_{10} T)^8
$$

Donde los valores de los coeficientes de a hasta i para la condutividad térmica y el calor específico se pueden ver en la tabla siguiente:
|                                 | Thermal Conductivity | Specific Heat |
|---------------------------------|----------------------|---------------|
| UNITS                           | W/(m-K)              | J/(kg-K)      |
| a                               | -0,90933             | 46,6467       |
| b                               | 5,751                | -314,292      |
| c                               | -11,112              | 866,662       |
| d                               | 13,612               | -1298,3       |
| e                               | -9,3977              | 1162,27       |
| f                               | 3,6873               | -637,795      |
| g                               | -0,77295             | 210,351       |
| h                               | 0,067336             | -38,3094      |
| i                               | 0                    | 2,96344       |
| data range                      | 4-300                | 4-300         |
| equation range                  | 1-300                | 4-300         |
| curve fit % error relative to data | 1                 | 5             |

Esta tabla está exactamente igual en la tabla de la pagina de Nist (CITAR JAVI).

Para el caso de la densidad, se decidió utilizar el valor de $\rho = 2.66 \ \text{g/cm}^3$, obtenida de (CITA). Se consideró este valor constante simplemente porque en la página de Nist no entregaban como podria ir variando este valor con respecto a la temperatura en este rango de temperatura y la de la tabla del libro VDI no era útil por el rango de temperatura. Es por eso que decidi utilizar una ficha técnica para obtener el valor especifico de la densidad del aluminio 5083.

Tal como se mencióno antes, para este modelo se considera que toda la pared del tanque esta inicialmente a temperatura ambiente de $Temperatura_tanque= 298,15 K$, en todas las capas de esta, ya que se esta considerando que el tanque todavia no ha sido precondicionado ni nada y que el nitrogeno Liquido entra a 77 K, que corresponde a la temperatura de saturación de este mismo. La idea de este modelo, es ver como va variando la temperatura del tanque, es decir, como se va enfriando al aplicarle este precondicionamiento de método con spray, hasta que la pared alcanza también la temperatura de 77 K.

Para este modelo, se consideró que el tanque tendría una altura $h= 0,6 m$, un radio interno de $r=0,2 m$. Estas condiciones se definieron en base al paper de ZHU [CITAR], cuyo tanque tiene las mismas caracteristicas, entonces permitia tener una comparación más cercana de los resultados obtenidos por mi modelo. Sin embargo, a diferencia de la charla relámpago 2 y del paper de Zhu, en este caso considere un espesor de $\delta= 10 mm$, debido a que como en este caso quiero ver como varia la temperatura en el espesor de la pared, 3 mm era muy poco para evaluar esta diferencia. 
Otros supuestos que considere fue que considero que el modelo esta basado en el tanque como tal, sin enfocarme en lo que pasa en la tapa superior e inferior del tanque, tal como se encuentra el modelo cryoevap. Este supuesto se realizó para simplificar el modelo y enfocarlo en lo que ocurre en la pared del Tanque. Además, tendría más sentido para después hacer la comparación con el modelo de cryevap sin precondicionamiento. Considere el supuesto de que durante el proceso de precondicionamiento, se mantiene la presión constante, es decir se mantiene la presión atmosferica, debido a que existe un venteo continuo y además el nitrógeno líquido entra siempre a 77 K. Por último, otro supuesto que consideré, fue considerar que no exitia acumulación de liquido en el fondo del tanque, es decir, hice el supuesto de que al final el liquido no alcanzará a llenarse, en el fondo del tanque, debido a que muchas de las gotas del nitrogeno se evaporaran ya sea al momento en que toca la pared o cuando el liquido escurra por la pared, por lo que, lo que llegue al fondo del tanque será muy poco. Para fundamentar este supuesto, me base en los resultados que obtuvo ZHU [CITA], en el cual menciona que  "la mayor parte de las gotas de nitrógeno líquido se evaporaban al descender a lo largo de la pared del tanque, por lo que apenas llegaba líquido a la parte inferior de dicha pared". 

De esta manera, la ecuación del balance, queda de la siguiente manera:


Ahora con respecto a las condiciones bordes:
Primero tal como mencioné antes, toda la pared del tanque parte a la temperatura inicial de:
$T_inicialpared= 298,15 K$

Es decir, está a temperatura ambiente.

Segundo, como no estoy considerando lo que pasa en las tapas del cilindro asumó que en ambas, las tapas del tanque no se están enfriando, debido a que me estoy enfocando en lo que ocurre en la pared vertical del tanque. Entonces para esto considero que no existe conducción en ninguna de las dos caras del cilindro, de esta maner en la ecuación de Fourier, que es la ecuación 70 del formulario de fenonemos de trasnporte, queda para cuando z=0 y z=H, de la siguiente forma:

$$
\left. \frac{\partial T}{\partial z} \right|_{z=0} = 0,
$$

$$
\left. \frac{\partial T}{\partial z} \right|_{z=H} = 0
$$

Tercero, como en la pared externa hay conducción porque las capas se van entregando calor pero al mismo tiempo también hay convección porque el aire también le esta entregando calor a la pared del tanque al final, en el espesor del tanque tambien variando la temperatura considerando estos dos fenomenos. Por eso se define la ley de fourier con respecto a r, con la convección del aire:

$$
-k \frac{\partial T}{\partial r} = h_o \left( T - T_{aire} \right) \quad \text{en } r = R + \delta
$$

Ec. 7(664): con esta ecuación voy a sacar el numero de Rayleigh, para despues sacar el Nu
$$
\text{Ra} = \frac{\beta g \Delta T L^3}{\nu \kappa},
$$
Luego calculo el Nu, considerando que esta ecuación es para una placa vertical
Ec.1 (pagina 667)
$$
\text{Nu} = \left\{ 0,825 + 0,387 \left[ \text{Ra} \, f_1(\text{Pr}) \right]^{1/6} \right\}^2
$$
Después le hago el ajuste con la ecuación de correción para que funcione con cuaquier fluido (Esto se lo pregunte a la IA, porque no lo entendia bien)
Ec.2 (pagina 667)
$$
f_1(\text{Pr}) = \left[ 1 + \left( \frac{0,492}{\text{Pr}} \right)^{9/16} \right]^{-16/9}
$$
Despues le hago otra corrección para ajustar a que al final esto corresponde a la pared del cilindro y no a una placa
Ec.3 (pagina 667)
$$
\text{Nu} = \text{Nu}_{\text{plate}} + 0,97 \frac{H}{D}
$$

Con eso puedo obtener el valor que me faltaba del coeficiente de transferencia de calor de la convección:
Ec. 9 (664)
$$
\text{Nu} = \frac{\alpha L}{\lambda}.
$$

Cuarto, ya ahore en la pared interna del taanque es la que entre directamente en contacto con el LN2, considero tanto la conducción que venia de las distintas capas de la pared como tambien la ebullición, debido a que el LN" va absorber este calor que tiene la pared, y la va a ir enfriando, entonces la pared no va aretener ese calor porque el LN2 lo va absorber

$$
k \left. \frac{\partial T}{\partial r} \right|_{r=R} = q_{in}(T, z)
$$

El punto es que $q_in$ depende de la temperatura que tenga la pared, entonces va a ir variando de acuerdo como se vaya enfriando con el LN2. Para describir esta parte que es la ebullición, no lo entendia muy bien al comienzo entonces le dije a NotebookLM (esto esta en la declaración de IA con la conversación), que me explicara todo lo que ocurria en el paper de ZHU [CITA], para asegurarme de entender bien que es lo que ocurria especificamente en ese paper y que no me lo mezclara con otras cosas, por eso no use claude para esta parte. Después leí el capitulo H2 del libro VDI, que me sirvio tambien mucho para entender como iba ocurriendo la ebullición. Es por esta razzón que  cuando voy explicando, como mi logica para esta parte , la pude entender bien con ZHU y el VDI

Entonces primero hay ebullición de pelicula, debido a que como la temperatura del LN2 y de la pared interna del tanque es muy distinta, como el LN2 esta a 77 K y la pared a 298,15 K, esto provoca que cuando las gotas de LN2 que salen del spray estan super cerca del borde de la pared  se evaporen de inmediato, por esta diferencia de temperatura muy grande. El punto es que como se va a comenzar a evaporar este LN2 rápido, al final se va a ir acumulando en este mismo borde entonces va generar que las mismas gotas no se terminen de evaporar por completo, o el resto de las gotas no puedan evaporarse tan rápido por esta especie de nube constante que se va formando en esta parte, por esta razón esta ebullición es mucho más lenta.

En base al paper de ZHU [CITA], se menciona que este hecho cambia cuando se alcanzan los 150 K, es por eso que decidi definir mi temperatura de Leindenfrost equivalente a estos 150 K, debido a que consideré que esta temperatura tambien tendria sentido para mi modelo, ya que estoy considerando el mismo material del tanque que es Aluminio 5083, con el mismo liquido criogenico LN2. Entonces, a medida que la pared se va enfriando cada vez más, la diferencia entre la temperatura de la pared con la del LN2, cada vez va disminuyendo mas y al mismo tiempo se va acercando a la temperatura de Leindenfrost. Entonces, cuando esto pasa y se alcanza esta temperatura de 150 K, pasa a ser ebullición de transición esta capa de nube se va a ir haciendo más pequeña, hasta que en un punto deja de existir y se pasa a ebullición nucleada, cuando ya la temperatura bajo de los 150 K, donde ya las gotas tocan por completo la pared y este calor se va liberando de forma mucho mas rapida.




Referencias bibliograficas:

Zhu, K., Li, Y., Ma, Y., Wang, J., Wang, L., & Xie, F. (2018). Influence of filling methods on the cool down performance and induced thermal stress distribution in cryogenic tank. Applied Thermal Engineering, 141, 1009-1019. https://doi.org/10.1016/j.applthermaleng.2018.06.030


FORMULARIO PROFE
https://www.metherbiomedical.com/es/liquid-nitrogen-tank-a-complete-guide-to-definition-types-uses-safety/
https://www.nist.gov/mml/acmd/aluminum-5083-o-uns-a95083
https://monpex.com/wp-content/uploads/GrupoMonpex-AleacionAluminio5083.pdf
file:///C:/Users/javyv/Downloads/VDI_HeatAtlas.pdf
