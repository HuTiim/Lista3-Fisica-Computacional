import numpy as np


def rk4(fun, tempos, y0):
    '''
    Método de Runge-Kutta de quarta ordem para resolver dy/dt = f(t, y).

    INPUT
        fun (callable): Função f(t, y) que define a EDO.
        y0 (float ou array): Condição inicial.
        tempos (iterable): Instantes de tempo nos quais a solução será calculada.

    OUTPUT
        y (array): Valores aproximados da solução nos instantes de tempos.
    '''
    y = [y0]

    for i in range(len(tempos)-1):
        t = tempos[i]
        dt = tempos[i+1] - t

        k1 = fun(t, y[-1])
        k2 = fun(t + dt/2, y[-1] + k1*dt/2)
        k3 = fun(t + dt/2, y[-1] + k2*dt/2)
        k4 = fun(t + dt, y[-1] + dt*k3)

        y.append(y[-1] + dt/6 * (k1 + 2*k2 + 2*k3 + k4))

    return np.array(y)

