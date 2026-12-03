%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Programa 2 de la Tarea 1 del Curso de Teoría y Práctica de Elementos 
%   Finitos.
% Posgrado en Matematicas-UNAM-CDMX.
% Profesor: Dr. Daniel Castañon Quiroz. 
%   e-mail: daniel.castanon@iimas.unam.mx
% Alumno: Lic. Mauro Rafael Félix Castañeda. 
%   e-mail: m.felix@ciencias.unam.mx
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Programa que aproxima numéricamente, utilizando elementos
%   finitos de Lagrange de primer grado, la solución débil del problema 
%   con valores en la frontera:
%                       -u''+ u'+ u = f  en (0,1)
%                       u(0) = 1; u'(1) = 0
%   donde f(x) = (x^2 - 4.*x + 1) * exp(x).
%
% Salida: 
%   Tabla de convergencia del error en la norma L2 y la seminorma 
%   H1 para 10, 20, 40, 80 y 160 sub-intervalos en el mallado. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Parámetros de entrada.
a = 0; % Punto extremo izquierdo del intervalo.
b = 1; % Punto extremo derecho del intervalo.
n_int_ini = 10; % Número inicial del total de sub-intervalos en el mallado.
n_ciclos = 5; % Número de ciclos de refinación pedido.

% Declaración de las funciones necesarias en el programa principal.
u = @u_exact_f; % La solución exacta del problema para comparar.
u_p = @der_u_exact_f; % La derivada de la solución exacta del problema para
                      % comparar.
f = @efe; % La función dada del problema.

u_inter = @u_inter_f; % La función del interpolador.
der_u_inter = @der_u_inter_f; % La función de la derivada del interpolador.

phi_mas = @phi_mas_f; % La parte con pendiente positiva de una función 
                      % sombrero.
phi_men = @phi_men_f; % La parte con pendiente negativa de una función
                      % sombrero.
der_phi_mas = @der_phi_mas_f; % La derivada de la parte con pendiente
                              % positiva de una función sombrero.
der_phi_men = @der_phi_men_f; % La derivada de la parte con pendiente
                             % negativa de una función sombrero.

% Las funciones de cuadratura Gaussiana para las diferentes situaciones que
% se necesitan.
cuadratura_Aloc = @cuadratura_Aloc_f; % Para la matriz de rigidez local.
cuadratura_bloc = @cuadratura_bloc_f; % Para el vector fuente local.
cuadratura_error = @cuadratura_error_f; % Para el cálculo de los errores.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Inicio del algoritmo
% Se inicializan en cero los arreglos necesarios para el ciclo principal
% del programa.
N_vec = zeros(1, n_ciclos); % Vector con el número de sub-intervalos en el 
                           % mallado.
L2_error_norm = zeros(1, n_ciclos); % Vector que contiene el error en la 
                                   % norma de L2 para cada ciclo.
H1_error_norm = zeros(1, n_ciclos); % Vector que contiene el error en la 
                                   % seminorma H1 para cada ciclo. 

% El refinamiento del mallado.
N_vec(1) = n_int_ini; % El número de sub-intervalos inicial.
for k=2:n_ciclos
    % El siguiente ciclo contiene el doble de puntos que el anterior.
    N_vec(k) = 2 * N_vec(k-1);
end

% El ciclo principal del programa.                                 
for k=1:n_ciclos
    n_int = N_vec(k); % Número de sub-intervalos actual.
    nodos = linspace(a, b, n_int+1); % Mallado equiespaciado.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%    
    %% Ensamble de la matriz de rigidez y el vector fuente.
    % Se inicializan en ceros.
    A = zeros(n_int+1, n_int+1); % La matriz global-
    A_loc = zeros(2, 2); % La matriz local.

    b_vec = zeros(n_int+1, 1); % El vector global.
    b_loc = zeros(2, 1); % El vector local.

    % Arreglo que contiene los índices de los nodos del intervalo en el que
    % se está trabajando en la iteración, denominado el arreglo de
    % conectividad. Contiene los índices de los nodos que hay dentro de
    % un sub-intervalo dado (que en este caso son sólo dos). Se inicializa 
    % en cero.
    con = zeros(2,1); 
   
    % Se itera en cada sub-intervalo.
    for e=1:n_int
        % Se llenan A_loc y b_loc usando cuadratura Gaussiana.
        % Nodos en el intervalo.
        c = nodos(e);
        d = nodos(e+1);

        % Para la matriz local.
        % Primer entrada.
        A_loc(1,1) = cuadratura_Aloc(c, d, nodos, e, e, der_phi_men,...
            der_phi_men, phi_men, phi_men);

        % Segunda entrada.
        A_loc(1,2) = cuadratura_Aloc(c, d, nodos, e+1, e, der_phi_mas,...
            der_phi_men, phi_men, phi_mas);

        % Tercera entrada.
        A_loc(2,1) = cuadratura_Aloc(c, d, nodos, e, e+1, der_phi_men,...
            der_phi_mas, phi_mas, phi_men);

        % Cuarta entrada.
        A_loc(2,2) = cuadratura_Aloc(c, d, nodos, e+1, e+1, der_phi_mas,...
            der_phi_mas, phi_mas, phi_mas);

        % Para el vector local.
        % Primera entrada.
        b_loc(1) = cuadratura_bloc(c, d, nodos, e, phi_men, f);

        % Segunda entrada.
        b_loc(2) = cuadratura_bloc(c, d, nodos, e+1, phi_mas, f);

        % Se llena el arreglo de conectividad para este sub-intervalo.
        con(1) = e;
        con(2) = e + 1;

        % Se itera sobre las componentes de A_loc y b_loc para el ensamble
        % de la matriz y el vector global.
        for i=1:2
            for j=1:2
                % Se hace uso de la correspondencia que hace el arreglo de
                % conectividad entre los índices de sus entradas y los
                % índices de los nodos en el sub-intervalo en cuenstión.
                A(con(i),con(j)) = A(con(i),con(j)) + A_loc(i,j);
            end
            b_vec(con(i)) = b_vec(con(i)) + b_loc(i);
        end
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Imposición las condiciones de Dirichlet de este problema.
    % Para la matriz de rigidez.
    A(1,1) = 1;
    A(1,2) = 0;
    % Para el vector fuente.
    b_vec(1) = 1; 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Resolución del sistema lineal.
    dofs = linsolve(A, b_vec); % Lo que se obtiene son los grados de 
                               % libertad del problema con el número de 
                               % sub-intervalos dado.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %% Cálculo del error entre la solución exacta y su interpolador.
    % Se inicializan los errores en cero.
    error_L2 = 0; % Para el error en la norma L2.
    error_H1 = 0; % Para el error en la seminorma H1.
 
    % Por la linealidad de la integral, se calcula el error sobre cada
    % sub-intervalo.
    for i=1:n_int
        % El error en la norma L2.
        error_L2 = error_L2 + cuadratura_error(nodos, dofs, i, u, u_inter);
        % El error en la seminorma H1.
        error_H1 = error_H1 + cuadratura_error(nodos, dofs, i, u_p, ...
            der_u_inter);
    end

    % Se guardan los valores de los errores en sus respectivos arreglos.
    L2_error_norm(k) = sqrt(error_L2);
    H1_error_norm(k) = sqrt(error_H1);  
end % Fin del ciclo principal.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Cálculo de la tasa de convergencia.
% Se inicializan en cero los arreglos con las tasas de convergencia de los
% errores en L2 y H1 respectivamente.
L2_err_rate = zeros(1, n_ciclos); % Tasa de decrecimiento del error en L2.
H1_err_rate = zeros(1, n_ciclos); % Tasa de decrecimiento del error en H1.

% La primer componente se le pone en uno pues no hay valores anteriores con
% los cuales comparar.
L2_err_rate(1) = 1.;
H1_err_rate(1) = 1.;

% Se calcula la tasa de convergencia para cada ciclo que se hizo del
% problema.
for i=2:n_ciclos
    L2_err_rate(i) = log(L2_error_norm(i) / L2_error_norm(i-1)) / log(0.5);
    H1_err_rate(i) = log(H1_error_norm(i) / H1_error_norm(i-1)) / log(0.5);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Creación de la tabla de convergencia.
cic = linspace(1, n_ciclos, n_ciclos); % Numeración por ciclo.
% Se crea la tabla.
tabla = table(cic', N_vec',L2_error_norm',L2_err_rate',H1_error_norm', ... 
    H1_err_rate','VariableNames',{'Ciclo', 'Número de sub-intervalos',... 
    'Error en la norma L2','Tasa de convergencia en la norma L2',... 
    'Error en la seminorma H1','Tasa de convergencia en la seminorma H1'});
% Se imprime la tabla en la terminal.
disp(tabla)
% Fin del programa.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Funciones usadas en el programa.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = efe(x)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   La función fuente del problema.
% Entrada: 
%   x (float): Número en donde se evalúa la función.
% Salida:
%   val (float): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    val = (x^2 - 4.*x + 1) * exp(x);
end 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = u_exact_f(x)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   La solución exacta del problema.
% Entrada: 
%   x (float): Número en donde se evalúa la función.
% Salida:
%   val (float): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    val = ((1-x)^2) * exp(x);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = der_u_exact_f(x)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Derivada de la solución exacta del problema.
% Entrada: 
%   x (float): Número en donde se evalúa la función.
% Salida:
%   val (float): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    val = (-1.) * (1. - x^2) * exp(x);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = phi_mas_f(x, nodos, i)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Da el valor de la parte con pendiente positiva de la función
%   sobrero en el intervalo i en el punto x.
% Entrada: 
%   x (float): Número en donde se evalúa la función.
%   nodos (arreglo): Los nodos del problema.
%   i (int): Índice de la función sombrero.
% Salida:
%   val (float): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Los nodos en cuestión.
    x0 = nodos(i-1);
    x1 = nodos(i);

    eps = 1e-6; % Tolerancia para compensar errores numéricos.
    if ( ( x + eps < x0 ) || ( x - eps > x1 ) )
        val = 0; % Si x está fuera del intervalo, la función vale cero.
    else
        val = ( x - x0 ) / ( x1 - x0 ); 
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = phi_men_f(x, nodos, i)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Da el valor de la parte con pendiente negativa de la función
%   sobrero en el intervalo i en el punto x.
% Entrada: 
%   x (float): Número en donde se evalúa la función.
%   nodos (arreglo): Los nodos del problema.
%   i (int): Índice de la función sombrero.
% Salida:
%   val (float): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x0 = nodos(i);
    x1 = nodos(i+1);
    eps = 1e-6;
    if ( ( x + eps < x0 ) || ( x - eps > x1 ) )
        val = 0;
    else
        val = (x - x0) / ( x1 - x0 );
        val = 1. - val;
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = der_phi_mas_f(x, nodos, i)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Da el valor de la derivada de la parte con pendiente positiva de la 
%   función sobrero en el intervalo i en el punto x.
% Entrada: 
%   x (float): Número en donde se evalúa la función.
%   nodos (arreglo): Los nodos del problema.
%   i (int): Índice de la función sombrero.
% Salida:
%   val (float): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x0 = nodos(i-1);
    x1 = nodos(i);
    eps = 1e-6;
    if ( ( x + eps < x0 ) || ( x - eps > x1 ) )
        val = 0;
    else
        val = 1. / ( x1 - x0 );
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = der_phi_men_f(x, nodos, i)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Da el valor de la derivada de la parte con pendiente negativa de la 
%   función sobrero en el intervalo i en el punto x.
% Entrada: 
%   x (float): Número en donde se evalúa la función.
%   nodos (arreglo): Los nodos del problema.
%   i (int): Índice de la función sombrero.
% Salida:
%   val (float): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x0 = nodos(i);
    x1 = nodos(i+1);
    eps = 1e-6;
    if ( ( x + eps < x0 ) || ( x - eps > x1 ) )
        val = 0;
    else
        val = (-1.) / ( x1 - x0 );
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = u_inter_f(x, nodos, dofs, i)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Da el valor del interpolador de la función u en el punto x,
%   considerando sólo el intervalo i.
% Entrada: 
%   x (float): Número en donde se evalúa la función.
%   nodos (arreglo): Los nodos del problema.
%   dofs (arreglo): Los grados de libertad del problema.
%   i (int): Índice de la función sombrero.
% Salida:
%   val (float): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Los nodos en cuestión.
    x0 = nodos(i);
    x1 = nodos(i+1);

    eps = 1e-6; % Tolerancia para compensar errores numéricos.
    if ( ( x + eps < x0 ) || ( x - eps > x1 ) )
        val = 0; % Si x está fuera del intervalo, la función vale cero.
    else
        h = x1 - x0; % La distancia entre los nodos.

        % Los grados de libertad en el intervalo.
        d1 = dofs(i);
        d2 = dofs(i+1);
    
        % Valor recurrente en ambas funciones sombrero definidas en el
        % intervalo.
        val_rec = ( x - x0 ) / h; 
    
        % El valor del interpolador en el intervalo i.
        val =  d2 * val_rec;
        val = val + ( d1 * ( 1. - val_rec ) );
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = der_u_inter_f(x, nodos, dofs, i)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Da el valor de la derivada del interpolador de la función u en el 
%   punto x, considerando sólo el intervalo i.
% Entrada: 
%   x (float): Número en donde se evalúa la función.
%   nodos (arreglo): Los nodos del problema.
%   dofs (arreglo): Los grados de libertad del problema.
%   i (int): Índice de la función sombrero.
% Salida:
%   val (float): El valor de la función en x.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x0 = nodos(i);
    x1 = nodos(i+1);
    eps=1e-6;
    if ( ( x + eps < x0 ) || ( x - eps > x1 ) )
        val = 0;
    else
        h = x1 - x0;
        d_1 = dofs(i);
        d_2 = dofs(i+1);
        val =  d_2 / h;
        val = val - ( d_1 / h );
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = cuadratura_Aloc_f(c, d, nodos, i, j, f1, f2, f3, f4)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Aproxima el valor de la integral, usando cuadratura Gaussiana, 
%   dada en la definición de la matriz de rigidez local, y dependiendo del 
%   intervalo en el que se esté y del orden de las funciones sombrero en 
%   tal intervalo.
% Entrada: 
%   c (float): Nodo izquierdo del intervalo.
%   d (float): Nodo derecho del intervalo.
%   nodos (arreglo): Los nodos del problema.
%   i (int): Índice de la función sombrero en el primer argumento de la
%       forma bilineal que define el problema en cuestión.
%   j (int): Índice de la función sombrero en el segundo argumento de la
%       forma bilineal que define el problema en cuestión.
%   f1 (function): Derivada de la función en el primer argumento de la
%       forma bilineal que define el problema en cuestión.
%   f2 (function): Derivada de la función en el segundo argumento de la
%       forma bilineal que define el problema en cuestión.
%   f3 (function): Función en el segundo argumento de la
%       forma bilineal que define el problema en cuestión.
%   f4 (function): Función en el primer argumento de la
%       forma bilineal que define el problema en cuestión.
% Salida:
%   val (float): El valor aproximado de la integral.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    h = d - c; % Distancia entre los nodos.

    %Los puntos necesarios en la cuadratura Gaussiana.
    x2 = 0.5 * (c + d);
    x1 = (-1.) * h * sqrt(3./5.) + x2;
    x3 = h * sqrt(3./5.) + x2;

    % Aproximación de la integral.
    val = 5. * ( f1(x1, nodos, i) * f2(x1, nodos, j) + ...
        f1(x1, nodos, i) * f3(x1, nodos, j) + ... 
        f4(x1, nodos, i) * f3(x1, nodos, j) );
    val = val + ( 8. * ( f1(x2, nodos, i) * f2(x2, nodos, j) + ...
        f1(x2, nodos, i) * f3(x2, nodos, j) + ... 
        f4(x2, nodos, i) * f3(x2, nodos, j) ) );
    val = val + ( 5. * ( f1(x3, nodos, i) * f2(x3, nodos, j) + ...
        f1(x3, nodos, i) * f3(x3, nodos, j) + ... 
        f4(x3, nodos, i) * f3(x3, nodos, j) ) );
    val = 0.5 * h *  val / 9.;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = cuadratura_bloc_f(c, d, nodos, e, f, g)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Aproxima el valor de la integral, usando cuadratura Gaussiana, 
%   dada en la definición del vector fuente local, y dependiendo de 
%   la función sombrero que se considere.
% Entrada: 
%   c (float): Nodo izquierdo del intervalo.
%   d (float): Nodo derecho del intervalo.
%   nodos (arreglo): Los nodos del problema.
%   e (int): Índice de la función sombrero que se considera. 
%   f (function): Función en el primer argumento del producto interior
%       que define el problema en cuestión.
%   g (function): Función en el segundo argumento del producto interior
%       que define el problema en cuestión.
% Salida:
%   val (float): El valor aproximado de la integral.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    h = d - c;
    x2 = 0.5 * (c + d);
    x1 = (-1.) * h * sqrt(3./5.) + x2;
    x3 = h * sqrt(3./5.) + x2;
    
    val = 5. * f(x1, nodos, e) * g(x1);
    val = val + ( 8. * f(x2, nodos, e) * g(x2));
    val = val + ( 5. * f(x3, nodos, e) * g(x3));
    val = 0.5 * h *  val / 9.;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [val] = cuadratura_error_f(nodos, dofs, i, f, g)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Aproxima el valor de la integral, usando cuadratura Gaussiana, 
%   del error entre la función exacta, o su derivada, y el interpolador o
%   su derivada, dependiendo de la norma que se considere y del intervalo
%   en el que se encuentre.
% Entrada: 
%   nodos (arreglo): Los nodos del problema.
%   dofs (arreglo): Los grados de libertad del problema.
%   i (int): Índice del intervalo en el que se encuentra.
%   f (function): La función de la solución exacta del problema 
%       o su dervidada.
%   g (function): La función del interpolador de la solución o su derivada.
% Salida:
%   val (float): El valor aproximado de la integral.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    a = nodos(i);
    b = nodos(i+1);
    h = b - a;
    x2 = 0.5 * (a + b);
    x1 = (-1.) * 0.5 * h * sqrt(3./5.) + x2;
    x3 = 0.5 * h * sqrt(3./5.) + x2;

    val = 5. * (f(x1) - g(x1, nodos, dofs,i))^2;
    val = val + 8. * (f(x2) - g(x2, nodos, dofs,i))^2;
    val = val + 5. * (f(x3) - g(x3, nodos, dofs,i))^2;
    val = 0.5 * h * val;
    val = val / 9.;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%