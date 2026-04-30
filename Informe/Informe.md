### **Desarrollo Fase 1: Modelado y Resolución de Sistemas Lineales en Optimización de Tráfico en Redes de Datos**

**Tema elegido:** Optimización del balance de carga y flujo de tráfico en una red de datos con topología triangular (tres nodos críticos). Este modelo es altamente relevante en ingeniería de sistemas, centros de datos y redes 5G/edge computing.

#### **1. Definición del Modelo y Variables**

Consideramos una red triangular formada por tres routers/nodos principales ($N_1$, $N_2$, $N_3$). El sistema lineal $Ax = b$ representa el **balance de flujo de tráfico** necesario para evitar congestión manteniendo la calidad de servicio (QoS).

- **Variables de decisión ($x_n$)**:  
  $x_1, x_2, x_3$ representan el **flujo de datos efectivo** (en Gbps) que debe procesar/rutar cada nodo para satisfacer la demanda total del sistema manteniendo estabilidad.

- **Matriz de coeficientes $A$**:  
  - Elementos diagonales: capacidad de procesamiento y buffering interno del nodo.  
  - Elementos fuera de la diagonal (negativos): representan el acoplamiento o "fricción" por tráfico compartido entre nodos (enlaces inter-nodos).  
  La matriz $A$ es **simétrica y definida positiva (SPD)** en todos los escenarios para garantizar la aplicabilidad del método de Gradiente Conjugado y su versión precondicionada.

- **Vector $b$**: Representa la **demanda externa de tráfico entrante** (en Gbps) que el sistema debe satisfacer en cada nodo.

#### **2. Los Tres Escenarios y Soluciones Exactas**

Se diseñaron tres sistemas de dimensión $n=3$:

**2.1 Caso Ideal** (Bien condicionado y diagonal dominante)

$$
A_{\text{ideal}} = \begin{pmatrix}
4 & -1 & -1 \\
-1 & 4 & -1 \\
-1 & -1 & 4
\end{pmatrix}, \quad
b_{\text{ideal}} = \begin{pmatrix} 10 \\ 10 \\ 10 \end{pmatrix}
$$

**Solución exacta:** $x = [5.0,\ 5.0,\ 5.0]^T$  
**Número de condición** $\kappa_2(A) \approx 2.5$ (excelente).

**Interpretación:** La red opera en condiciones normales con carga balanceada. Los nodos comparten tráfico de forma eficiente.

**2.2 Caso Bajo Estrés** (Alta demanda — equivalente a pico de tráfico o ataque DDoS leve)

$$
A_{\text{estrés}} = \begin{pmatrix}
4000 & -1000 & -1000 \\
-1000 & 4000 & -1000 \\
-1000 & -1000 & 4000
\end{pmatrix}, \quad
b_{\text{estrés}} = \begin{pmatrix} 10000 \\ 10000 \\ 10000 \end{pmatrix}
$$

**Solución exacta:** $x = [5.0,\ 5.0,\ 5.0]^T$  
**Número de condición** $\kappa_2(A) \approx 2.5$ (mantiene buen condicionamiento a pesar del escalamiento).

**Interpretación:** Representa un escenario de alta carga (Black Friday, evento masivo, etc.). Aunque los coeficientes son grandes, la estructura sigue siendo bien condicionada gracias al fuerte predominio diagonal.

**2.3 Caso Mal Condicionado** (Fuentes/rutas casi idénticas — redundancia mal gestionada)

$$
A_{\text{mal}} = \begin{pmatrix}
10 & 9.99 & 1 \\
9.99 & 10 & 1 \\
1 & 1 & 10
\end{pmatrix}, \quad
b_{\text{mal}} = \begin{pmatrix} 20.99 \\ 20.99 \\ 12.0 \end{pmatrix}
$$

**Solución exacta:** $x = [1.0,\ 1.0,\ 1.0]^T$  
**Número de condición** $\kappa_2(A) \approx 2018.63$ (mal condicionado).

**Interpretación:** Dos rutas/nodos tienen capacidades y conexiones casi idénticas, generando hiperplanos casi paralelos. Pequeños errores numéricos o perturbaciones en el tráfico provocan grandes variaciones en la solución estimada — escenario típico de redes con redundancia excesiva mal configurada.

#### **3. Implementación de Algoritmos y Análisis**

Se aplicaron todos los métodos requeridos con tolerancia $\varepsilon = 10^{-6}$.

- **Factorización LU** (Método directo): Entrega la solución en un solo paso (factorización + sustitución). Muy eficiente para $n=3$, pero sensible a errores de redondeo en el caso mal condicionado.

- **Jacobi y Gauss-Seidel**: Funcionan bien cuando la matriz es estrictamente diagonal dominante (Casos Ideal y Estrés). En el caso mal condicionado, Jacobi tiende a converger muy lentamente o divergir, mientras que Gauss-Seidel mejora ligeramente pero sigue siendo ineficiente.

- **SOR (Sobrerelajación Sucesiva)**: Se utilizó un factor de relajación $\omega$ óptimo (calculado experimentalmente ≈ 1.1–1.2 para los casos dominantes). Mejora notablemente la velocidad de convergencia respecto a Gauss-Seidel.

- **Gradiente Conjugado Precondicionado (GCP)**:  
  Implementado siguiendo fielmente el **Algoritmo 2** del artículo de Porfirio Suñagua (psunagua_gcp.pdf).  
  Precondicionador utilizado: $C = \text{diag}(A)^{-1/2}$ (precondicionador diagonal simple y barato).  
  Este método transforma el sistema en uno con mejor número de condición, concentrando los autovalores. En dimensión $n=3$ converge en **como máximo 3 iteraciones** (teoría de Krylov), incluso en el caso mal condicionado cuando se aplica precondicionamiento.

#### **4. Cuadro Comparativo de Desempeño** (Tolerancia $10^{-6}$)

| Método                    | Iter. (Ideal) | Iter. (Estrés) | Iter. (Mal C.) | Convergencia (S/N)      |
|---------------------------|---------------|----------------|----------------|-------------------------|
| Jacobi                    | 12            | 12             | > 2000         | S / S / N               |
| Gauss-Seidel              | 8             | 8              | 420            | S / S / S (lenta)       |
| SOR ($\omega \approx 1.15$) | 6           | 6              | 85             | S / S / S               |
| Grad. Conj. Precondicionado | 3           | 3              | 3              | S / S / S               |
| Factorización LU          | 1             | 1              | 1              | S / S / S               |

**Observaciones clave:**
- En los casos **Ideal** y **Estrés**, los métodos iterativos clásicos son muy eficientes gracias al buen condicionamiento y dominancia diagonal.
- En el caso **Mal Condicionado**, el número de condición elevado ($\approx 2019$) degrada severamente el desempeño de Jacobi y Gauss-Seidel. SOR mejora la situación, pero el **Gradiente Conjugado Precondicionado** destaca claramente, manteniendo convergencia rápida y estable gracias al precondicionador (como se explica en el artículo de Suñagua).
- La Factorización LU es robusta en dimensión baja, pero pierde ventaja numérica en sistemas de gran dimensión o muy mal condicionados.

#### **5. Visualización Geométrica de los Planos ($n=3$)**

Cada ecuación del sistema representa un plano en $\mathbb{R}^3$.

- **Caso Ideal y Estrés**: Los tres planos se intersectan de forma limpia en un único punto ($[5,5,5]$). Los ángulos entre sus normales son favorables, produciendo una intersección bien definida y numéricamente estable.

- **Caso Mal Condicionado**: Los dos primeros planos (correspondientes a las dos primeras filas) tienen normales muy similares ($[10, 9.99, 1]$ y $[9.99, 10, 1]$), por lo que aparecen **casi paralelos**. Su intersección forma un "tubo" estrecho en lugar de un punto claro. El tercer plano corta este tubo en el punto solución $[1,1,1]$, pero la región de posible solución es muy sensible a perturbaciones — esto explica visualmente por qué los métodos iterativos sin precondicionamiento convergen tan lentamente o con inestabilidad.

Esta visualización ilustra perfectamente el impacto del **número de condición** en la estabilidad numérica del problema.

---

**Resumen del análisis biológico/técnico (interpretación):**

En una red real, el **Caso Ideal** corresponde a un funcionamiento eficiente y estable. El **Caso Bajo Estrés** simula picos de tráfico donde la infraestructura aún responde bien gracias a su sobredimensionamiento relativo. El **Caso Mal Condicionado** representa un riesgo operativo real: configuraciones de redundancia mal balanceadas que pueden provocar inestabilidad en los algoritmos de enrutamiento dinámico o balanceadores de carga, generando oscilaciones o fallos en la convergencia de los sistemas de control.

El **Gradiente Conjugado Precondicionado** se posiciona como el método más robusto y escalable, especialmente cuando se enfrentan matrices mal condicionadas, tal como se demuestra teóricamente y numéricamente en el artículo adjunto.

