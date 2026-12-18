# Topes nubosos GOES-19

Loop animado de los topes nubosos del GOES-19 (ABI canal 13, infrarrojo) con rayos del GLM como capa opcional, para el NEA y Sudamérica.

Imágenes: NOAA/NESDIS/STAR, sector Southern South America. El canal 13 se publica cada 10 minutos y los rayos cada 5, con unos 10 a 12 minutos de demora.

Se puede instalar en el celular desde el navegador ("Agregar a pantalla de inicio").

## Lluvia estimada (GOES-19)

El botón de la gota superpone la lluvia que estima el satélite (NOAA/NESDIS Enterprise Rain Rate, RRQPE, 2 km cada 10 minutos) y pasa los topes a gris. Es una estimación experimental, no radar.

- La tarea `.github/workflows/lluvia.yml` corre cada 5 minutos: baja los archivos nuevos del bucket público `noaa-enterprise-rainrate-pds`, los pasa a PNG con la geometría del sector SSA (`scripts/lluvia.py`) y los publica en la rama `lluvia`, que se rehace con un solo commit en cada corrida.
- La app lee `index.json` y los PNG de esa rama desde raw.githubusercontent.com.
- GitHub no garantiza el minuto exacto de las tareas programadas y puede pausarlas si el repositorio pasa 60 días sin actividad. Para correrla a mano: pestaña **Actions**, **Lluvia estimada GOES-19**, **Run workflow**.

El botón "Radar oficial del SMN" abre https://www.smn.gob.ar/radar (los datos del radar no son abiertos).

## Compartir

El botón de compartir arma un flyer vertical (9:16) animado con el mismo formato que la app de Alertas: encabezado verde, fechas, mapa animado, escala y pie gris con el logo de la Municipalidad. El texto que lo acompaña lleva la firma de la Subsecretaría en negrita. La tipografía Nunito (`fonts/`) se distribuye bajo la licencia SIL Open Font License 1.1.

## Actualización automática

- La app revisa si hay una imagen nueva cada 2 minutos, al volver a la pestaña o a la app, y al recuperar la conexión. Si quedó atrás (pantalla apagada, app en segundo plano o un cuadro que NOAA no publicó), busca el último cuadro y trae todos los que faltaban de una vez.
- La lluvia estimada: GitHub dispara las tareas programadas con mucha demora (cada 4 a 6 horas en la práctica), así que cada corrida de `lluvia.yml` se queda trabajando hasta 5 h 30 min y revisa cada 5 minutos. La siguiente corrida programada queda en espera y arranca al terminar la anterior.
