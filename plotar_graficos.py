import csv
import matplotlib.pyplot as plt

def carregar_dados_csv(caminho_csv):
    dados = {}
    with open(caminho_csv, mode='r', encoding='utf-8') as file:
        reader = csv.DictReader(file)
        for row in reader:
            est = row['estrutura']
            solver = row['solver']
            
            if est not in dados:
                dados[est] = {}
            if solver not in dados[est]:
                dados[est][solver] = {'u': [], 'vh': [], 'f': []}
                
            u_val = float(row['deslocamento_m'])
            f_val = float(row['forca_aplicada_kN'])
            vh_val = float(row['deslocamento_relativo_vh']) if row['deslocamento_relativo_vh'] != 'N/A' else 0.0
            
            dados[est][solver]['u'].append(u_val)
            dados[est][solver]['vh'].append(vh_val)
            dados[est][solver]['f'].append(f_val)
            
    return dados

def gerar_graficos():
    caminho_csv = 'resultados_analise_porticos.csv'
    dados = carregar_dados_csv(caminho_csv)
    
    plt.style.use('seaborn-v0_8-whitegrid' if 'seaborn-v0_8-whitegrid' in plt.style.available else 'default')
    plt.rcParams.update({
        'font.size': 11,
        'axes.labelsize': 12,
        'axes.titlesize': 13,
        'legend.fontsize': 10,
        'xtick.labelsize': 10,
        'ytick.labelsize': 10,
        'figure.titlesize': 14
    })
    
    # Plotar APENAS como PONTOS (sem linhas de conexão)
    styles = {
        'linear': {'label': 'Análise Linear', 'color': '#d9534f', 'linestyle': '', 'linewidth': 0, 'marker': 'o', 'markersize': 8},
        'newton_raphson': {'label': 'Newton-Raphson (Controle de Carga)', 'color': '#0275d8', 'linestyle': '', 'linewidth': 0, 'marker': 's', 'markersize': 4},
        'arc_length': {'label': 'Comprimento de Arco (Arc-Length)', 'color': '#2ca02c', 'linestyle': '', 'linewidth': 0, 'marker': '^', 'markersize': 3}
    }

    # --- 1. Pórtico de Williams ---
    if 'portico_de_williams' in dados:
        fig, ax = plt.subplots(figsize=(8.5, 6), dpi=300)
        est_w = dados['portico_de_williams']
        
        for solver_key, cfg in styles.items():
            if solver_key in est_w:
                x_vals = est_w[solver_key]['vh']
                y_vals = [-f for f in est_w[solver_key]['f']]
                
                ax.plot(x_vals, y_vals, label=cfg['label'], color=cfg['color'], 
                        linestyle='', linewidth=0, 
                        marker=cfg['marker'], markersize=cfg['markersize'], alpha=0.8)

        ax.set_title("Pórtico de Williams (Williams Toggle Frame)\nPontos de Carga $P$ x Deslocamento Relativo Ápice ($v/h$)", pad=12, fontweight='bold')
        ax.set_xlabel("Deslocamento Relativo no Ápice ($v / h = -u_y / h$)", labelpad=8)
        ax.set_ylabel("Carga Aplicada $P$ [kN]", labelpad=8)
        ax.grid(True, linestyle='--', alpha=0.6)
        ax.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.95)
        plt.tight_layout()
        plt.savefig("grafico_portico_de_williams.png")
        print("Gráfico salvo como pontos: grafico_portico_de_williams.png")
        plt.close()

    # --- 2. Pórtico de Lee ---
    if 'portico_de_lee' in dados:
        fig, ax = plt.subplots(figsize=(8.5, 6), dpi=300)
        est_l = dados['portico_de_lee']
        
        for solver_key, cfg in styles.items():
            if solver_key in est_l:
                x_vals = [-u for u in est_l[solver_key]['u']]
                y_vals = [-f for f in est_l[solver_key]['f']]
                
                ax.plot(x_vals, y_vals, label=cfg['label'], color=cfg['color'], 
                        linestyle='', linewidth=0, 
                        marker=cfg['marker'], markersize=cfg['markersize'], alpha=0.8)

        ax.set_title("Pórtico de Lee (Lee's Frame)\nPontos de Carga $P$ x Deslocamento Vertical no Nó 11", pad=12, fontweight='bold')
        ax.set_xlabel("Deslocamento Vertical Descendente $v_{11} = -u_{y,11}$ [m]", labelpad=8)
        ax.set_ylabel("Carga Aplicada $P$ [kN]", labelpad=8)
        ax.grid(True, linestyle='--', alpha=0.6)
        ax.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.95)
        plt.tight_layout()
        plt.savefig("grafico_portico_de_lee.png")
        print("Gráfico salvo como pontos: grafico_portico_de_lee.png")
        plt.close()

    # --- 3. Figura Lado a Lado (Comparativa Geral) ---
    fig, axes = plt.subplots(1, 2, figsize=(16, 6), dpi=300)
    
    # Williams Subplot
    if 'portico_de_williams' in dados:
        ax = axes[0]
        est_w = dados['portico_de_williams']
        for solver_key, cfg in styles.items():
            if solver_key in est_w:
                x_vals = est_w[solver_key]['vh']
                y_vals = [-f for f in est_w[solver_key]['f']]
                ax.plot(x_vals, y_vals, label=cfg['label'], color=cfg['color'], 
                        linestyle='', linewidth=0, 
                        marker=cfg['marker'], markersize=cfg['markersize'], alpha=0.8)
        ax.set_title("Pórtico de Williams\n(Deslocamento Relativo Ápice $v/h$)", fontweight='bold')
        ax.set_xlabel("Deslocamento Relativo ($v / h$)")
        ax.set_ylabel("Carga Aplicada $P$ [kN]")
        ax.grid(True, linestyle='--', alpha=0.6)
        ax.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.9)

    # Lee Subplot
    if 'portico_de_lee' in dados:
        ax = axes[1]
        est_l = dados['portico_de_lee']
        for solver_key, cfg in styles.items():
            if solver_key in est_l:
                x_vals = [-u for u in est_l[solver_key]['u']]
                y_vals = [-f for f in est_l[solver_key]['f']]
                ax.plot(x_vals, y_vals, label=cfg['label'], color=cfg['color'], 
                        linestyle='', linewidth=0, 
                        marker=cfg['marker'], markersize=cfg['markersize'], alpha=0.8)
        ax.set_title("Pórtico de Lee\n(Deslocamento Vertical Descendente $v_{11}$ [m])", fontweight='bold')
        ax.set_xlabel("Deslocamento Vertical Descendente $v_{11}$ [m]")
        ax.set_ylabel("Carga Aplicada $P$ [kN]")
        ax.grid(True, linestyle='--', alpha=0.6)
        ax.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.9)

    plt.tight_layout()
    plt.savefig("graficos_porticos_comparativo.png")
    print("Gráfico comparativo salvo como pontos: graficos_porticos_comparativo.png")
    plt.close()

if __name__ == '__main__':
    gerar_graficos()
