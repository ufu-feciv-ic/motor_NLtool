# Relatório de Análise — Pórtico de Williams Original (`portico_williams_original.json`)

Este documento apresenta a análise comparativa entre a **Análise Linear**, a **Análise Não-Linear de Newton-Raphson (Controle de Carga)** e a **Análise Não-Linear de Comprimento de Arco (Arc-Length)** para os dados originais do **Pórtico de Williams** (*Williams Toggle Frame 1964 Benchmark*), extraídos do arquivo [portico_williams_original.json](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/portico_williams_original.json).

---

## 1. Parâmetros do Benchmark Imperial (Williams 1964)

- **Unidades**: Comprimento em polegadas (`in`), Força em libras (`lb`).
- **Geometria**:
  - Ápice inicial no Nó 6 ($x = 12.936\text{ in}, y = 0.368\text{ in}$). Altura inicial do ápice $h = 0.368\text{ in}$.
  - Apoios engastados nos Nós 1 ($x=0, y=0$) e 11 ($x=25.872\text{ in}, y=0$).
- **Propriedades Físicas**:
  - $EA = 1,885,000.0\text{ lb}$
  - $EI = 9,274.0\text{ lb}\cdot\text{in}^2$
- **Normalização do Eixo $X$**:
  - Deslocamento relativo no ápice: $v/h = -u_{y,6} / 0.368$.

---

## 2. Destaques da Instabilidade e Divergência do Newton-Raphson

- **Colapso Exato do Newton-Raphson no Ponto Limite**:
  - O solver de **Newton-Raphson (Controle de Carga)** avançou com precisão até a carga crítica limite do arco: **$P_{cr} = 32.40\text{ lb}$ ($v/h = 0.5859$)**.
  - No passo 109 ($P = 32.70\text{ lb}$), o controle de carga forçado **divergiu e colapsou** por não existir solução de equilíbrio estático acima de $P_{cr}$.
- **Rastreamento Pós-Crítico com o Comprimento de Arco (Arc-Length)**:
  - O **Arc-Length (500 passos)** atravessou com perfeição o ponto crítico de pico $P_{cr} \approx 32.7\text{ lb}$, superou a região de achatamento do arco ($v/h = 1.0$) e seguiu pelo ramal ascendente do arco invertido até $P > 71.0\text{ lb}$ ($v/h = 1.77$).

---

## 3. Resumo Comparativo dos Solvers

| Solver | Passos Concluídos | Iterações Totais | Ponto Máximo Registrado | Status / Comportamento |
| :--- | :---: | :---: | :---: | :--- |
| **Linear** | 1 | 1 | $v/h = 0.4895$, $P = 1.00\text{ lb}$ | Relação elástica indeformada linear |
| **Newton-Raphson** | 108 | 324 | **$v/h = 0.5859$, $P = 32.40\text{ lb}$** | **Colapsou no Passo 109 ($P = 32.70\text{ lb}$)** |
| **Arc-Length** | **500** | **1000** | **$v/h = 1.7732$, $P = 71.33\text{ lb}$** | **Mapeou a trajetória pós-crítica completa** |

---

## 4. Gráfico de Pontos Discretos (Força $P$ [lb] x $v/h$)

![Gráfico Pórtico de Williams Original](/Users/Arthur%20Pena/.gemini/antigravity-cli/brain/a9593134-a3ee-45ae-8513-f1786fa8d14d/grafico_portico_williams_original.png)

---

## 5. Arquivos Gerados na Raiz do Repositório

- [resultados_williams_original.csv](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/resultados_williams_original.csv): Tabela CSV com os dados da simulação imperial.
- [plotar_williams_original.py](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/plotar_williams_original.py): Script de geração do gráfico em pontos discretos.
- [grafico_portico_williams_original.png](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/grafico_portico_williams_original.png): Imagem em alta resolução do gráfico.
- [relatorio_williams_original.md](file:///C:/Users/Arthur%20Pena/Documents/GitHub/motor_NLtool/relatorio_williams_original.md): Este relatório na raiz do projeto.

---
