import csv
import matplotlib.pyplot as plt

def gerar_grafico():
    caminho_csv = 'resultados_williams_original.csv'
    dados = {'linear': {'vh': [], 'f': []}, 'newton_raphson': {'vh': [], 'f': []}, 'arc_length': {'vh': [], 'f': []}}
    
    with open(caminho_csv, mode='r', encoding='utf-8') as file:
        reader = csv.DictReader(file)
        for row in reader:
            solver = row['solver']
            vh_val = float(row['deslocamento_relativo_vh'])
            f_val = float(row['forca_aplicada_lb'])
            if solver in dados:
                dados[solver]['vh'].append(vh_val)
                dados[solver]['f'].append(f_val)
                
    plt.style.use('seaborn-v0_8-whitegrid' if 'seaborn-v0_8-whitegrid' in plt.style.available else 'default')
    plt.rcParams.update({
        'font.size': 11,
        'axes.labelsize': 12,
        'axes.titlesize': 13,
        'legend.fontsize': 10,
        'figure.titlesize': 14
    })
    
    fig, ax = plt.subplots(figsize=(8.5, 6), dpi=300)
    
    styles = {
        'linear': {'label': 'Análise Linear', 'color': '#d9534f', 'marker': 'o', 'markersize': 8},
        'newton_raphson': {'label': 'Newton-Raphson (Controle de Carga)', 'color': '#0275d8', 'marker': 's', 'markersize': 4},
        'arc_length': {'label': 'Comprimento de Arco (Arc-Length)', 'color': '#2ca02c', 'marker': '^', 'markersize': 3}
    }
    
    for solver_key, cfg in styles.items():
        if dados[solver_key]['vh']:
            ax.plot(dados[solver_key]['vh'], dados[solver_key]['f'], label=cfg['label'],
                    color=cfg['color'], linestyle='', linewidth=0,
                    marker=cfg['marker'], markersize=cfg['markersize'], alpha=0.8)

    ax.set_title("Pórtico de Williams Original (Williams 1964 Benchmark)\nPontos de Carga $P$ [lb] x Deslocamento Relativo Ápice ($v/h$)", pad=12, fontweight='bold')
    ax.set_xlabel("Deslocamento Relativo no Ápice ($v / h = -u_y / h$)", labelpad=8)
    ax.set_ylabel("Carga Aplicada $P$ [lb]", labelpad=8)
    ax.grid(True, linestyle='--', alpha=0.6)
    ax.legend(loc='upper right', frameon=True, facecolor='white', framealpha=0.95)
    plt.tight_layout()
    plt.savefig("grafico_portico_williams_original.png")
    print("Gráfico gerado com sucesso: grafico_portico_williams_original.png")
    plt.close()

if __name__ == '__main__':
    gerar_grafico()
