"""Física Geral - AS2
Faz os cálculos do relatório de Runge-Kutta e gera os gráficos.

Correr com: python AS2_Calculos_Runge_Kutta.py
"""
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP, localcontext
import argparse
import csv
import mpmath as mp

ORDENS = (2, 3, 4)


def derivada(v):
    # m = k = 1, por isso a aceleração é só v^2
    return v * v


def passo_rk(v, h, ordem):
    k1 = derivada(v)
    if ordem == 2:
        # Heun
        k2 = derivada(v + h * k1)
        return v + h * (k1 + k2) / 2, (k1, k2)
    k2 = derivada(v + h * k1 / 2)
    if ordem == 3:
        k3 = derivada(v - h * k1 + 2 * h * k2)
        return v + h * (k1 + 4 * k2 + k3) / 6, (k1, k2, k3)
    if ordem == 4:
        k3 = derivada(v + h * k2 / 2)
        k4 = derivada(v + h * k3)
        return v + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6, (k1, k2, k3, k4)
    raise ValueError('ordem tem de ser 2, 3 ou 4')


def integrar(passo, numero_passos):
    h = mp.mpf(passo)  # string para não haver chatices com floats
    dados = {}
    for ordem in ORDENS:
        v = mp.mpf(1)
        linhas = []
        for n in range(numero_passos + 1):
            t = n * h
            if n < numero_passos:
                seguinte, estagios = passo_rk(v, h, ordem)
            else:
                seguinte, estagios = v, ()
            linhas.append((t, v, estagios))
            v = seguinte
        dados[ordem] = linhas
    return dados


def exata(t):
    # em t=1 dá polo, por isso None
    if mp.almosteq(t, 1):
        return None
    return 1 / (1 - t)


def formatar(valor, casas=4):
    if valor is None:
        return 'Indefinida'
    with localcontext() as ctx:
        ctx.prec = 60
        unidade = Decimal(1).scaleb(-casas)
        if abs(valor) < mp.mpf('1e7'):
            return str(Decimal(mp.nstr(valor, 50)).quantize(
                unidade, rounding=ROUND_HALF_UP)).replace('.', ',')
        expoente = int(mp.floor(mp.log10(abs(valor))))
        mantissa = Decimal(mp.nstr(valor / mp.power(10, expoente), 50)).quantize(
            unidade, rounding=ROUND_HALF_UP)
        if abs(mantissa) >= 10:
            mantissa /= 10
            expoente += 1
        return str(mantissa).replace('.', ',') + 'e' + str(expoente)


def escrever_csv(pasta, nome, cabecalho, linhas):
    # utf-8-sig para o Excel não ficar com caracteres estranhos
    with (pasta / nome).open('w', encoding='utf-8-sig', newline='') as f:
        escritor = csv.writer(f, delimiter=';')
        escritor.writerow(cabecalho)
        escritor.writerows(linhas)


def tabela_estagios(pasta, nome, dados, indices):
    cab = ['t (s)']
    for o in ORDENS:
        cab += [f'v RK{o} (m/s)'] + [f'k{i} RK{o} (m/s^2)' for i in range(1, o + 1)]
    linhas = []
    for n in indices:
        linha = [formatar(dados[2][n][0], 2)]
        for o in ORDENS:
            _, v, ks = dados[o][n]
            linha += [formatar(v)] + ([formatar(k) for k in ks] if ks else ['N/A'] * o)
        linhas.append(linha)
    escrever_csv(pasta, nome, cab, linhas)


def gerar_graficos(pasta, a, b):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10})
    for j, dados, indices in [(1, a, range(11)), (2, b, range(90, 101)),
                              (3, b, range(90, 106))]:
        fig, ax = plt.subplots(figsize=(8, 4.7), layout='constrained')
        for o, cor, marca in [(2, '#b35b28', 'o'), (3, '#48815b', 's'), (4, '#376596', '^')]:
            ax.plot([float(dados[o][n][0]) for n in indices],
                    [float(min(dados[o][n][1], mp.mpf('1e100'))) for n in indices],
                    marker=marca, ms=4, color=cor,
                    label='RK2 (Heun)' if o == 2 else f'RK{o}')
        x = np.linspace(0 if j == 1 else .9, .9999, 1000)
        ax.plot(x, 1 / (1 - x), 'k--', lw=1.2, label='Expressão exata')
        if j == 3:
            x = np.linspace(1.0001, 1.05, 700)
            ax.plot(x, 1 / (1 - x), 'k--', lw=1.2)
        ax.axvline(1, color='#7e3232', ls=':', label='t = 1 s')
        ax.set(xlabel='t (s)', ylabel='v (m/s)')
        ax.set_ylim((-150, 250) if j == 3 else (0, 100 if j == 1 else 1000))
        ax.set_xlim((0, 1.01) if j == 1 else (.895, 1.055 if j == 3 else 1.005))
        ax.grid(alpha=.22)
        ax.legend(loc='upper left', fontsize=9)
        fig.savefig(pasta / f'AS2_grafico_{j}.png', dpi=200)
        plt.close(fig)


def verificar(a, b):
    # correr outra vez com mais precisão para confirmar que os valores não mudam
    with mp.workdps(120):
        for original, novo in [(a, integrar('0.1', 11)), (b, integrar('0.01', 105))]:
            for o in ORDENS:
                for linha, outra in zip(original[o], novo[o]):
                    assert formatar(linha[1]) == formatar(outra[1])
                    assert [formatar(k) for k in linha[2]] == [formatar(k) for k in outra[2]]
    # valores que pus no relatório
    for dados, n, esperado in [(a, 10, ['22,2908', '54,0320', '81,9964']),
                               (b, 100, ['209,7237', '539,0774', '819,9102'])]:
        assert [formatar(dados[o][n][1]) for o in ORDENS] == esperado


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--saida', type=Path, default=Path(__file__).resolve().parent / 'resultados_AS2')
    args = parser.parse_args()
    args.saida.mkdir(parents=True, exist_ok=True)
    mp.mp.dps = 90
    a = integrar('0.1', 11)
    b = integrar('0.01', 105)
    verificar(a, b)
    tabela_estagios(args.saida, 'Q1a_estagios.csv', a, range(12))
    # na tabela b tiro os estágios da última linha
    b_tabela = {o: list(b[o][:102]) for o in ORDENS}
    for o in ORDENS:
        t, v, _ = b_tabela[o][-1]
        b_tabela[o][-1] = (t, v, ())
    tabela_estagios(args.saida, 'Q1b_estagios.csv', b_tabela, range(90, 102))
    escrever_csv(args.saida, 'Q1c_avanco.csv', ['h (s)', 't (s)', 'RK2', 'RK3', 'RK4'],
                 [[h, formatar(d[2][n][0], 2)] + [formatar(d[o][n][1]) for o in ORDENS]
                  for h, d, n in [('0,1', a, 11), ('0,01', b, 101)]])
    escrever_csv(args.saida, 'Q1d_comparacao.csv', ['t (s)', 'Exata (m/s)', 'RK2', 'RK3', 'RK4'],
                 [[formatar(b[2][n][0], 2), formatar(exata(b[2][n][0]))] +
                  [formatar(b[o][n][1]) for o in ORDENS] for n in range(90, 106)])
    erros = []
    for o in ORDENS:
        erros.append([f'RK{o}'] + [formatar(abs(d[o][n][1] - 10) / 10 * 100, 6)
                                   for d, n in [(a, 9), (b, 90)]])
    escrever_csv(args.saida, 'Erros_relativos.csv', ['Método', 'h=0,1: erro (%)', 'h=0,01: erro (%)'], erros)
    malhas = [integrar(h, n) for h, n in [('0.02', 25), ('0.01', 50), ('0.005', 100)]]
    convergencia = []
    for o in ORDENS:
        e = [abs(d[o][-1][1] - 2) for d in malhas]
        convergencia.append([f'RK{o}', 2**o, formatar(e[0]/e[1]), formatar(e[1]/e[2])])
    escrever_csv(args.saida, 'Convergencia.csv', ['Método', 'Fator esperado', '0,02 / 0,01', '0,01 / 0,005'], convergencia)
    gerar_graficos(args.saida, a, b)
    print('Verificação com 120 algarismos concluída: valores apresentado estáveis.')
    print('Valores em t=1 s (h=0,1):', [formatar(a[o][10][1]) for o in ORDENS])
    print('Valores em t=1 s (h=0,01):', [formatar(b[o][100][1]) for o in ORDENS])
    print('Tabelas CSV e três gráficos PNG guardados em:', args.saida.resolve())
    print('Depois de t=1 s a conta continua mas já não é solução do problema inicial.')


if __name__ == '__main__':
    main()
