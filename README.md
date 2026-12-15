# Transición de fase en 1D con la ecuación de Allen-Cahn

Simulación en MATLAB de cómo se separan y se mueven dos fases en un material, con un modelo de campo de fase. Muestra la evolución temporal del sistema y comprueba que su energía libre siempre disminuye, como exige la Segunda Ley de la Termodinámica.

![Evolución de los dominios y de la energía libre](img/evolucion_dominios.gif)

*Desde una mezcla desordenada se forman dominios de las dos fases (φ = +1 y φ = −1). Las interfases desaparecen de a poco y la energía libre baja con ellas.*

## El modelo

El parámetro de orden φ(x, t) vale +1 en una fase y −1 en la otra, y evoluciona según

$$\frac{\partial \phi}{\partial t} = M\left(\varepsilon^2 \frac{\partial^2 \phi}{\partial x^2} - f'(\phi)\right), \qquad f(\phi) = \frac{(\phi^2-1)^2}{4} - h\left(\phi - \frac{\phi^3}{3}\right)$$

- **ε** fija el ancho de la interfase y **M**, la rapidez del proceso.
- **h** es la fuerza impulsora: con h = 0 ambas fases son igual de estables; con h > 0 gana la fase +1.
- En los bordes no hay flujo (Neumann).

Todas las variables son adimensionales.

## Resultados

### 1. Formación y eliminación de dominios (h = 0)

![Mapa espacio-tiempo, perfiles y energía](img/evolucion_dominios.png)

| t | Energía libre F | Interfases |
|---:|---:|---:|
| 1 | 2,40 | 10 |
| 5 | 0,91 | 6 |
| 10 | 0,57 | 4 |
| 200 | 0,57 | 4 |
| 400 | 0,42 | 3 |
| 1000 | 0,28 | 2 |

El sistema se ordena rápido al principio. Después casi se detiene, porque en 1D dos interfases separadas se atraen con una fuerza que decae exponencialmente con la distancia. Al final quedan dos interfases, y la energía coincide con la teórica, 2σ = 0,283, con una diferencia de 0,1 %.

### 2. Avance de un frente (h = 0,2)

![Avance del frente y comparación con la teoría](img/avance_frente.png)

El frente avanza a velocidad constante. La teoría predice v = √2 ε M h = 0,0424 y la simulación da 0,0423 (0,3 % de diferencia).

### 3. Verificación del método

| N | Δx | Error L₂ | Orden |
|---:|---:|---:|---:|
| 101 | 0,1000 | 7,32·10⁻³ | – |
| 201 | 0,0500 | 1,75·10⁻³ | 2,07 |
| 401 | 0,0250 | 4,32·10⁻⁴ | 2,02 |
| 801 | 0,0125 | 1,08·10⁻⁴ | 2,00 |

El error baja con orden 2, como corresponde al esquema. Con mallas demasiado gruesas (Δx = 0,5 y 1,0) el frente se detiene por un efecto puramente numérico, el anclaje de malla (*grid pinning*).

## Método numérico

- **Espacio:** diferencias finitas centrales de 2.º orden, con nodos fantasma en los bordes.
- **Tiempo:** Forward Euler, con Δt al 40 % de la cota de estabilidad de Von Neumann.
- **Parámetros de la evolución temporal:** L = 10, M = 1, ε = 0,15, N = 301, Δx = 0,033, Δt = 0,0099.

## Cómo ejecutarlo

Desde la carpeta `src`:

```matlab
evolucion_temporal        % secciones 1 y 2: figuras y animación (se guardan en img/)
convergencia_y_anclaje    % sección 3: convergencia y anclaje de malla
```

- `evolucion_temporal.m` funciona en MATLAB y en GNU Octave. Las figuras de este repositorio se generaron con Octave 8.4.
- `convergencia_y_anclaje.m` requiere MATLAB R2019b o posterior.

La condición inicial del caso 1 es ruido con semilla fija, así que el resultado es reproducible. Esa semilla se eligió porque muestra fusiones tardías; con otras cambian el número de dominios y los tiempos.

## Autoría

Proyecto del curso ICF130, Fundamentos de Termodinámica Aplicada (Universidad Técnica Federico Santa María, 2026), de Sofía Galaz Meléndez, Duván Arévalo Gormaz y Aracelli Gálvez González.

La simulación de evolución temporal (`evolucion_temporal.m`) se agregó después de la entrega y se desarrolló con apoyo de Claude (Anthropic).

## Referencia

Allen, S. M. y Cahn, J. W. (1979). A microscopic theory for antiphase boundary motion and its application to antiphase domain coarsening. *Acta Metallurgica*, 27(6), 1085–1095. https://doi.org/10.1016/0001-6160(79)90196-2
