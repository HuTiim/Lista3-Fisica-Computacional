# Lista 3 — Métodos numéricos aplicados a equações diferenciais

## Relatório didático

### Resumo

Este trabalho apresenta a formulação e a resolução numérica de problemas descritos por equações diferenciais ordinárias (EDOs). Foram implementados os métodos de Euler e Runge–Kutta de quarta ordem (RK4) e utilizados integradores do `scipy.integrate.solve_ivp`. Os métodos foram aplicados à queda livre com resistência linear do ar, ao oscilador harmônico criticamente amortecido, ao modelo presa–predador de Lotka–Volterra e à simulação de órbitas em um sistema com Sol, Terra, Júpiter e Lua. Os resultados são examinados por meio de soluções exatas quando disponíveis, gráficos temporais, retratos de fase e verificações numéricas das leis de Kepler.

**Palavras-chave:** equações diferenciais ordinárias; métodos numéricos; Euler; Runge–Kutta; oscilador amortecido; Lotka–Volterra; mecânica celeste.

### 1. Contexto e objetivos

Equações diferenciais são usadas para descrever a evolução temporal de sistemas físicos e biológicos. Em muitos casos, não há solução analítica simples; por isso, métodos numéricos permitem aproximar o estado do sistema em instantes escolhidos e comparar sua evolução sob diferentes condições iniciais ou parâmetros.

O objetivo desta lista foi praticar a conversão de modelos de ordem superior em sistemas de primeira ordem, implementar e comparar esquemas numéricos de integração e interpretar as soluções no tempo e no espaço de fases. Também se estudou como as hipóteses e os parâmetros de um modelo afetam a dinâmica observada.

### 2. Metodologia

Para uma EDO escrita como $\dot y=f(t,y)$, foram implementados dois métodos explícitos:

- **Euler:** usa a inclinação no início de cada passo para avançar a solução. Seu erro local é da ordem de $\mathcal{O}(\Delta t^2)$ e o erro global, de $\mathcal{O}(\Delta t)$.
- **RK4:** combina quatro avaliações da função derivada por passo. Seu erro local é da ordem de $\mathcal{O}(\Delta t^5)$ e o erro global, de $\mathcal{O}(\Delta t^4)$.

Como comparação, foi utilizado `solve_ivp`, da biblioteca SciPy, que oferece métodos adaptativos; quando não especificado, o método padrão é `RK45`. Na simulação planetária foi escolhido `DOP853`, com tolerâncias explícitas. Os resultados numéricos foram visualizados com Matplotlib e, quando havia solução analítica, comparados com ela.

### 3. Problemas estudados e resultados

#### 3.1 Queda livre com amortecimento linear

Adotou-se a equação para a velocidade

$$\frac{dv}{dt}=g-\frac{g}{u_a}v,$$

com $g=10\,\mathrm{m/s^2}$ e velocidade terminal $u_a=5\,\mathrm{m/s}$. A solução exata usada como referência é

$$v(t)=u_a+(v_0-u_a)e^{-gt/u_a}.$$

Foram consideradas as velocidades iniciais $v_0=10, 5, 0, -5$ e $-10\,\mathrm{m/s}$. Euler, RK4 e `solve_ivp` foram comparados para diferentes passos de tempo; além dos gráficos, o notebook calcula o erro máximo de Euler e RK4 em relação à solução exata para uma discretização fina. A solução mostra a aproximação de todas as trajetórias à velocidade terminal $5\,\mathrm{m/s}$, com diferenças numéricas mais evidentes para passos maiores; RK4 tende a acompanhar melhor a referência analítica do que Euler para o mesmo passo.

#### 3.2 Oscilador harmônico criticamente amortecido

O oscilador foi escrito como o sistema

$$\dot x=v,\qquad \dot v=-\omega_0^2x-2\gamma\omega_0v,$$

com razão de amortecimento $\gamma=1$, frequência natural $\omega_0=2\pi$, e condições iniciais $x(0)=1$ e $v(0)=0$. Para essas condições, a solução analítica é

$$x(t)=(1+\omega_0t)e^{-\omega_0t},\qquad v(t)=-\omega_0^2t\,e^{-\omega_0t}.$$

As soluções de Euler, RK4 e `solve_ivp` são comparadas com a solução exata para diferentes passos. O retrato de fase $(x,v)$ parte de $(1,0)$ e converge para o equilíbrio $(0,0)$ sem oscilações, comportamento característico do amortecimento crítico. A escala do campo vetorial pode deixar a trajetória visualmente comprimida; isso é uma questão de apresentação gráfica, não uma mudança na solução do sistema.

#### 3.3 Modelo presa–predador de Lotka–Volterra

O modelo utilizado foi

$$\frac{dx}{dt}=\alpha x-\beta xy,\qquad
\frac{dy}{dt}=\delta xy-\gamma y,$$

em que $x$ representa a população de presas e $y$, a de predadores. Foram adotados $\alpha=1.5$, $\beta=0.4$, $\delta=0.1$ e $\gamma=0.4$, com estado inicial $(x(0),y(0))=(10,10)$, integrando-se de $t=0$ a $t=100$ com `solve_ivp`.

O equilíbrio positivo do modelo ocorre em

$$x^*=\frac{\gamma}{\delta}=4,\qquad y^*=\frac{\alpha}{\beta}=3.75.$$

Os gráficos apresentam a variação temporal das duas populações, o campo de direções e a trajetória no espaço de fases. No modelo ideal sem mecanismos adicionais de saturação ou limitação de recursos, as populações apresentam oscilações acopladas em torno do equilíbrio; o retrato de fase permite observar conjuntamente os ciclos de crescimento e redução das duas populações.

#### 3.4 Órbitas e leis de Kepler

O movimento foi formulado a partir da gravitação newtoniana. As equações de segunda ordem foram reduzidas a um sistema de primeira ordem usando, para cada corpo móvel, as componentes de posição e velocidade. A integração considera as atrações do Sol e as interações gravitacionais mútuas entre Terra, Júpiter e Lua; o Sol é mantido fixo na origem. A integração foi feita com `solve_ivp`, método `DOP853`, e tolerâncias numéricas especificadas no notebook.

Foram examinadas órbitas ao longo de 12 anos com a massa de Júpiter igual a $1$, $10$ e $100$ vezes seu valor de referência. Também foram comparados cenários para o movimento Terra–Lua com a massa da Terra multiplicada por $10$ e a distância Terra–Lua multiplicada por $1$ ou $20$. Esses experimentos ilustram como mudanças de massa e distância alteram a dinâmica calculada.

Para Terra e Júpiter, o notebook calcula as distâncias mínima e máxima ao Sol, estima a velocidade areolar ao longo da trajetória e estima o período orbital para comparar $T^2/R^3$. Assim, os gráficos e cálculos permitem discutir, respectivamente, a variação periélio–afélio, a constância aproximada da área varrida por unidade de tempo (segunda lei de Kepler) e a relação entre período e escala orbital (terceira lei). A comparação é numérica e depende da duração de integração, da discretização e das aproximações do modelo.

### 4. Síntese dos resultados

Os exemplos mostram que os métodos de integração reproduzem tendências físicas qualitativamente coerentes e que a escolha do passo influencia a precisão. A comparação com soluções analíticas na queda livre e no oscilador fornece referências diretas para avaliar o erro numérico. No oscilador crítico, a trajetória converge sem oscilar; em Lotka–Volterra, as populações evoluem de forma acoplada; e, no problema gravitacional, as órbitas e grandezas orbitais permitem investigar as leis de Kepler e a sensibilidade a parâmetros.

Os notebooks privilegiam gráficos e cálculos reproduzíveis. Os resultados numéricos detalhados da simulação planetária (por exemplo, mínimos, máximos, variação relativa da velocidade areolar e valores estimados de $T^2/R^3$) são impressos durante a execução e não estão transcritos aqui; portanto, devem ser gerados novamente para uma análise quantitativa específica.

### 5. Limitações e considerações

- Os modelos de queda livre e Lotka–Volterra são idealizados: não incluem, respectivamente, variações de densidade/arrasto com a velocidade nem limites de recursos e efeitos populacionais adicionais.
- Na simulação planetária, o Sol permanece fixo; seu movimento de resposta às massas dos demais corpos não é integrado. A precisão das verificações orbitais também depende da discretização temporal, das tolerâncias e do intervalo simulado.
- O indicador $T^2/R^3$ é calculado com o raio médio amostrado da órbita. Para órbitas excêntricas, essa estimativa não é idêntica à formulação da terceira lei em termos do semieixo maior.
- A apresentação do campo vetorial do oscilador pode exigir ajuste de escala para tornar a trajetória mais legível; a escala dos eixos não altera a dinâmica calculada.

### 6. Organização do repositório

- [amortecimentos_lineares.ipynb](amortecimentos_lineares.ipynb): queda livre com amortecimento linear e oscilador crítico; comparação entre métodos e soluções exatas.
- [quedalivre.ipynb](quedalivre.ipynb): experimentos iniciais de integração numérica para a equação da velocidade na queda livre.
- [lotka_volterra.ipynb](lotka_volterra.ipynb): modelo presa–predador e retrato de fase.
- [orbitas_planetas.ipynb](orbitas_planetas.ipynb): sistema gravitacional e verificações numéricas das leis de Kepler.
- [edos/euler.py](edos/euler.py), [edos/rk4.py](edos/rk4.py) e [edos/scipy.py](edos/scipy.py): implementações e interface para os métodos de integração.

### 7. Execução

É necessário ter Python, NumPy, Matplotlib, SciPy e Jupyter instalados. A partir da pasta do projeto, abra os notebooks no Jupyter ou no VS Code e execute as células em ordem. Os módulos locais em `edos/` são importados pelos notebooks; por isso, execute-os a partir da raiz do repositório.

### 8. Gráficos selecionados

#### 8.1 Amortecimentos lineares

##### 8.1.1 Queda livre com resistência linear

<p align="center">
  <img src="assets/amortecimentos_lineares-1.png" alt="Comparação dos métodos para queda livre" width="85%">
</p>

A velocidade tende à velocidade terminal para todas as condições iniciais. Euler, RK4 e `solve_ivp` apresentam concordância crescente à medida que o passo é reduzido.

##### 8.1.2 Oscilador criticamente amortecido

| Evolução no tempo | Retrato de fase |
|---|---|
| <img src="assets/amortecimentos_lineares-6.png" alt="Posição e velocidade do oscilador" width="100%"> | <img src="assets/amortecimentos_lineares-7.png" alt="Retrato de fase do oscilador" width="100%"> |

O sistema converge ao equilíbrio $(0,0)$ sem oscilações. A comparação entre solução exata, Euler, RK4 e `solve_ivp` permite visualizar o efeito do método numérico e do passo de tempo.

#### 8.2 Modelo presa–predador de Lotka–Volterra

<p align="center">
  <img src="assets/lotka_volterra-1.png" alt="Lotka-Volterra no tempo e no espaço de fases" width="85%">
</p>

À esquerda, as populações variam periodicamente ao longo do tempo. À direita, a trajetória fechada no espaço de fases ilustra os ciclos acoplados entre presas e predadores.

#### 8.3 Órbitas planetárias

| Efeito da massa de Júpiter | Movimento Terra–Lua |
|---|---|
| <img src="assets/orbitas_planetas-1.png" alt="Órbitas com diferentes massas de Júpiter" width="100%"> | <img src="assets/orbitas_planetas-2.png" alt="Órbita Terra-Lua com massa terrestre ampliada" width="100%"> |

| Alteração da distância Terra–Lua | Distâncias ao Sol |
|---|---|
| <img src="assets/orbitas_planetas-3.png" alt="Órbita Terra-Lua em diferentes distâncias" width="100%"> | <img src="assets/orbitas_planetas-4.png" alt="Distâncias de Terra e Júpiter ao Sol" width="100%"> |

Os gráficos comparam cenários planetários e mostram a sensibilidade das órbitas às massas e às distâncias. A série temporal das distâncias ao Sol permite a análise periélio–afélio e a estimativa de grandezas associadas às leis de Kepler.

### 9. Conclusão

A atividade integrou modelagem matemática, implementação computacional e interpretação física. A comparação entre Euler, RK4 e `solve_ivp` destacou o papel da ordem e do tamanho do passo na integração de EDOs. As aplicações mostraram como soluções numéricas podem ser confrontadas com resultados analíticos e usadas para investigar sistemas sem solução fechada simples, desde oscilações populacionais até dinâmica orbital.