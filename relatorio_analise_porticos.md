# Relatório de Análise Estrutural dos Pórticos (`dados_porticos_estruturais.json`)

Este documento apresenta os resultados atualizados plotados exclusivamente **como pontos discretos (scatter plot)** para os benchmarks do arquivo [dados_porticos_estruturais.json](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/dados_porticos_estruturais.json), acompanhados da explicação sobre os métodos para avançar a análise de Newton-Raphson nas proximidades do ponto de instabilidade.

---

## 1. Gráficos de Pontos Discretos (Força x Deslocamento)

> Os gráficos abaixo foram atualizados para representar os resultados exclusivamente através de **pontos isolados (marcadores discretos)** por passo de cálculo, eliminando linhas contínuas de interpolação.

![Gráficos Comparativos em Pontos](/Users/Arthur%20Pena/.gemini/antigravity-cli/brain/a9593134-a3ee-45ae-8513-f1786fa8d14d/graficos_porticos_comparativo.png)

### 1.1. Pórtico de Williams (Pontos $P$ x $v/h$)
![Pórtico de Williams](/Users/Arthur%20Pena/.gemini/antigravity-cli/brain/a9593134-a3ee-45ae-8513-f1786fa8d14d/grafico_portico_de_williams.png)

### 1.2. Pórtico de Lee (Pontos $P$ x $v_{11}$ [m])
![Pórtico de Lee](/Users/Arthur%20Pena/.gemini/antigravity-cli/brain/a9593134-a3ee-45ae-8513-f1786fa8d14d/grafico_portico_de_lee.png)

---

## 2. Como Fazer o Newton-Raphson Avançar Mais no Ponto de Instabilidade?

O método de Newton-Raphson convencional sob **controle de carga** impõe um incremento positivo de força $\Delta P > 0$. Ao atingir o ponto limite de carga ($P_{cr}$, onde $\frac{dP}{du} = 0$), não existe solução de equilíbrio na direção de carga crescente, o que causa a divergência clássica.

Para fazer o Newton-Raphson avançar mais e contornar a instabilidade, é possível utilizar três estratégias numéricas principais:

### 1. Controle de Deslocamento (*Displacement Control Newton-Raphson*)
- Em vez de incrementar a carga $\Delta P$, fixa-se um incremento de deslocamento $\Delta u_{alvo}$ no nó crítico (ex: $\Delta v$ no ápice).
- A carga $P$ passa a ser uma incógnita do sistema.
- **Vantagem**: Permite que o Newton-Raphson atravesse pontos limites de carga ($P_{cr}$) e siga a curva descendente ($\frac{dP}{du} < 0$), desde que o deslocamento $u$ não inverta o sinal (*displacement snap-back*).

### 2. Sub-incrementos Adaptativos de Carga (*Adaptive Micro-Stepping*)
- Reduz-se drasticamente o tamanho do passo de carga nas proximidades de $P_{cr}$ (ex: $\Delta P \to 10^{-4} P_{cr}$).
- **Efeito**: Permite que o Newton-Raphson chegue a fração de décimos de porcentagem do topo exato da curva crítica ($P_{cr}$) antes do colapso final.

### 3. Busca em Linha (*Line Search*) e Amortecimento Residual
- Aplica-se um fator de escala $\eta \in (0, 1]$ no vetor de correção $\Delta u_{k+1} = u_k + \eta \cdot \delta u$.
- O parâmetro $\eta$ minimiza o resíduo $R(u)$, estabilizando a convergência quando a matriz tangente $K_T$ fica quase singular ($\det K_T \approx 0$).

---

## 3. Arquivos Atualizados na Raiz do Repositório

- [plotar_graficos.py](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/plotar_graficos.py): Script Python configurado para exibição **exclusiva como pontos discretos**.
- [resultados_analise_porticos.csv](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/resultados_analise_porticos.csv): Dados tabulares dos 500 passos.
- Imagens PNG dos Gráficos em Pontos:
  - [grafico_portico_de_williams.png](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/grafico_portico_de_williams.png)
  - [grafico_portico_de_lee.png](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/grafico_portico_de_lee.png)
  - [graficos_porticos_comparativo.png](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/graficos_porticos_comparativo.png)
- [relatorio_analise_porticos.md](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/relatorio_analise_porticos.md): Este relatório na raiz do repositório.

---
