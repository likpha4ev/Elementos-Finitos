%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Programa 2 de la Tarea 2 del Curso de Teoría y Práctica de Elementos 
%   Finitos.
% Posgrado en Matemáticas-UNAM-CDMX.
% Profesor: Dr. Daniel Castañon Quiroz. 
%   e-mail: daniel.castanon@iimas.unam.mx
% Alumno: Lic. Mauro Rafael Félix Castañeda. 
%   e-mail: m.felix@ciencias.unam.mx
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Programa que aproxima numéricamente utilizando los elementos finitos de
%   Lagrange de primer grado la solución débil del siguiente problema con
%   valores en la frontera:
%
%           -div(\kappa * grad(u)) = f  en  \Omega = (0,1)x(0,1)
%                                u = 0  en  \partial \Omega
%  
%   Donde:
%
%       \kappa(x,y) = 1 + x^2;
%       f(x,y) = 8*pi*sin(4*pi*y)*(4*pi*(1+x^2)*sin(4*pi*x)-x*cos(4*pi*x)).
%
%   Se realiza el interpolador y se crea tabla de convergencia del error 
%   entre la solución aproximada y la solución exacta del problema, que es
%
%                   u(x,y) = sin(4*pi*x) * sin(4*pi*y).
%
% Salida: 
%   Tabla de convergencia del error en las normas L2 y H1 para la familia
%   de mallas proporcionada en la página del curso. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Declaración de las funciones necesarias en el programa principal.
%clear;clc; 
u = @u_f; % Función exacta.
grad_u = @grad_u_f; % Gradiente de la función exacta..
f = @f_func; % Función fuente.
kappa = @kappa_f; % Función dada en el problema.
function_L2_error = @function_L2_error_f; % Función a integrar para el 
                                          % error en la norma L2.
function_H1_error = @function_H1_error_f; % Función a integrar para el 
                                          % error en la norma H1.
L1_norm = @L1_norm_f; % Función que calcula el error entre la función a
                  % interpolar y su interpolador.
calcular_tabla = @calcular_tabla_f; % Función que calcula los diferentes
                                    % vectores necesarios para crear la
                                    % tabla de convergencia.
make_table = @make_table_f; % Función que crea la tabla de convergencia.

%% El algoritmo principal del programa.
% Los archivos de la familia de mallas proporcionada. 
msh_filenames = ["square_1.m" "square_2.m" "square_3.m"...
                 "square_4.m" "square_5.m" "square_6.m"]; 

% Se crean los vectores con la información requerida.
[n_refinaciones, h_vec, err_L2, err_rate_L2, err_H1, ...
    err_rate_H1] = calcular_tabla_f(msh_filenames, f, kappa, u, ...
    grad_u, function_L2_error, function_H1_error, L1_norm);

% Se crea la tabla.
make_table(n_refinaciones, h_vec, err_L2, err_rate_L2, err_H1, err_rate_H1)

% Fin del algoritmo.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Funciones usadas en el programa.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function u_x_y = u_f(punto)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   La función exacta del problema.
% Entrada: 
%   punto (Arreglo de 1x2 de floats): Vector en donde se evalúa la función.
% Salida:
%   u_x_y (float): El valor de la función en el punto.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x = punto(1); y = punto(2); % Las coordenadas.

    u_x_y = sin(4*pi*x) * sin(4*pi*y); 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function grad_u_x_y = grad_u_f(punto)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   El gradiente de la función exacta del problema.
% Entrada: 
%   punto (Arreglo de 1x2 de floats): Vector en donde se evalúa 
%       el gradiente de la función.
% Salida:
%   grad_u_x_y (float): El valor del gradiente de la función en el punto.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x = punto(1); y = punto(2); % Las coordenadas.

    grad_u_x_y = (4 * pi) * [cos(4*pi*x)*sin(4 * pi* y) ...
        cos(4*pi*y)*sin(4 * pi* x)];
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function val_kappa = kappa_f(punto)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función dada en el problema.
% Entrada: 
%   punto (Arreglo de 1x2 de floats): Vector en donde se evalúa 
%       la función dada.
% Salida:
%   val_kappa (float): El valor de la función dada en el problema en el
%       punto.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x = punto(1); % La coordenada.

    val_kappa = 1 + x^2;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function val_f = f_func(punto)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   La función fuente del problema.
% Entrada: 
%   punto (Arreglo de 1x2 de floats): Vector en donde se evalúa 
%       la función fuente.
% Salida:
%   val_f (float): El valor de la función fuente en el punto.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x = punto(1); y = punto(2);% Las coordenadas.

    val_f = 8*pi*sin(4*pi*y)*(4*pi*(1+x^2)*sin(4*pi*x)-x*cos(4*pi*x));
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function J_K = J_matriz(msh, K)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula la matriz de la transformación afín T_K.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está transformando.
% Salida:
%   J_K (Arreglo de 2x2 de floats): La matriz de la transformación afín.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se escoge enumerar las aristas del simplejo como viene en la
    % estructura mesh.
    z_0 = msh.nodes(msh.elems_nodes_conn(K,1),1:2); % Nodo 0.
    z_1 = msh.nodes(msh.elems_nodes_conn(K,2),1:2); % Nodo 1.
    z_2 = msh.nodes(msh.elems_nodes_conn(K,3),1:2); % Nodo 2.

    % Las columnas de la matriz.
    col_1 = z_1 - z_0;
    col_2 = z_2 - z_0;

    % Se define la matriz como la traspuesta de la matriz cuyos renglones
    % son las columnas que deseamos que tenga.
    J_K = [col_1; col_2]';
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function punto_K = T_K_transf_f(msh, K, punto_ref)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula la transformación afín T_K que va del simplejo de
%   referencia al simplejo K.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está transformando.
%   punto_ref (Arreglo de 1x2 de floats): Punto en el simplejo de
%       referencia.
% Salida:
%   punto_K (Arreglo de 1x2 de floats): El punto en el simplejo K.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    J_K = J_matriz(msh, K); % Se calcula la matriz de la transformación.

    % El punto a donde se transforma el origen.
    z_0 = msh.nodes(msh.elems_nodes_conn(K,1),1:2);

    % Se realiza la transformación y se trasponen los vectores a
    % convenciencia.
    punto_K = (J_K * punto_ref' + z_0')';
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function punto_ref = T_K_transf_inverse_f(msh, K, punto_K)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula la inversa de la 
%   transformación afín T_K. Ahora se va del simplejo K al de referencia.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está transformando.
%   punto_K (Arreglo de 1x2 de floats): Punto en el simplejo K.
% Salida:
%   punto_K (Arreglo de 1x2 de floats): El punto en el simplejo de 
%       referencia.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    J_K = J_matriz(msh, K); % Se calcula la matriz de la transformación.

    % Punto que es la preimagen del origen.
    z_0 = msh.nodes(msh.elems_nodes_conn(K,1),1:2);

    % Se realiza la transformación inversa y se traspone a conveniencia.
    b = punto_K - z_0;
    punto_ref = (J_K \ b')';
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function coord_baric_i = coord_baricentricas(punto_ref)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor de la i-ésima coordenada baricéntrica del
%   punto dado.
% Entrada: 
%   i (int): índice de la coordenada baricéntrica.
%   punto_ref (Arreglo de 1x2 de floats): Punto del que se quiere conocer 
%       la i-ésima coordenada baricéntrica.
% Salida:
%   coord_baric_i (Arreglo de 3x2 de floats): El valor de las 
%       coordenadas baricéntricas, acomodados por renglones.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    x = punto_ref(1); y = punto_ref(2); % Las coordenadas del punto.

    % Dependiendo del índice, i.e, del renglón, 
    % se calcula la coordenada baricéntrica.
    coord_baric_i = [1 - x - y; x; y];
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function grad_coord_baric_i = grad_coord_baricentricas()
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor del gradiente de la función que da la 
%       i-ésima coordenada baricéntrica.
% Entrada: 
%   NONE (No se necesita entrada, pues el gradiente es constante.)
% Salida:
%   grad_coord_baric_i (Arreglo de 3x2 de ints): El valor del gradiente de 
%       la función que da las coordenadas baricéntricas, ordenados por 
%       renglones.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % El gradiente de las diferentes coordenadas baricéntricas.
    grad_coord_baric_i = [-1 -1; 1 0; 0 1];
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function value_shape_function_K = shape_function_K(msh, K, punto)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor de las funciones de forma en el 
%   simplejo K, acorde a la definción de los Elementos Finitos 
%   de Lagrange de primer grado y la transformación Pullback.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   punto (Arreglo de 3x2 de floats): Punto en donde se evalua la i-ésima
%       función de forma.
% Salida:
%   value_shape_function_K_i (Arreglo de 3x1 de floats): El valor de la 
%       las funciones de forma arreglados como una matriz de 3x1.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se transforma el punto en el simplejo K al de referencia, acorde a
    % la transformación Pullback.
    punto_ref = T_K_transf_inverse_f(msh, K, punto);

    % Se aplica la definción de la función de forma de los Elementos
    % Finitos de Lagrange en el simplejo de referencia. Las cuales son
    % simplemente las coordenadas baricéntricas.
    value_shape_function_K = coord_baricentricas(punto_ref);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function grad_shape_function_K = grad_shape_function_K(msh, K)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor del gradiente de las funciones de 
%   forma en el simplejo K, acorde a la definción de los Elementos Finitos
%   de Lagrange de primer grado y la transformación Pullback. 
%   
%   Nota: No se necesita evaluar en ningún punto, pues el gradiente es 
%   constante sobre todo el simplejo. 
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
% Salida:
%   grad_shape_function_K_i (Arreglo de 3x2 de floats): El valor del 
%       gradiente de la í-esima función de forma.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    J_K = J_matriz(msh, K); % Se calcula la matriz Jacobiana.

    % Se calcula el gradiente de las coordenadas baricéntricas.
    grad_shape_function_ref_simplex = grad_coord_baricentricas();

    % Se aplica la regla de la cadena debido a la transformación Pullback.
    grad_shape_function_K = grad_shape_function_ref_simplex / J_K;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function val_funcion_fuente = funcion_fuente(msh, K, f_x_y, i, punto_gauss)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que se integra cuando se calcula el valor de la forma lineal
%   del problema variacional sobre el simplejo K.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   f_x_y (Función): Función fuente del problema.
%   i (int): índice de la función de forma que se le aplica la forma
%       lineal.
%   punto_gauss (Arreglo de 1x2 de floats): El punto de Gauss en donde se
%   evalúa la función.
% Salida:
%   val_funcion_fuente (Float): El valor de la función.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se lleva primero el punto de Gauss a su imagen en el simplejo K,
    % acorde con el teorema del cambio de variable.
    punto_K = T_K_transf_f(msh, K, punto_gauss);

    % Se obtienen las funciones de forma en el punto transofrmado.
    value_shape_function_K = shape_function_K(msh, K, punto_K);

    % Se rescata solamente el valor de la i-ésima función de forma. 
    theta_K_i = value_shape_function_K(i,1);

    % El valor final de la función.
    val_funcion_fuente = f_x_y(punto_K) * theta_K_i;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function val_funcion_rigidez = funcion_rigidez(msh, K, kappa, i, j, ...
    punto_gauss)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que se integra cuando se calcula el valor de la forma bilineal
%   del problema variacional sobre el simplejo K.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   kappa (Función): Función dada en el problema.
%   i (int): índice de la primera función de forma a la que se le aplica la
%       forma bilineal.
%   j (int): índice de la segunda función de forma a la que se le aplica la
%       forma bilineal.
%   punto_gauss (Arreglo de 1x2 de floats): El punto de Gauss en donde se
%       evalúa la función.
% Salida:
%   val_funcion_rigidez (Float): El valor de la función.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se lleva primero el punto de Gauss a su imagen en el simplejo K,
    % acorde con el teorema del cambio de variable.
    punto_K = T_K_transf_f(msh, K, punto_gauss);

    % Se calcula el gradiente de las funciones de forma.
    grad_shape_function = grad_shape_function_K(msh, K);

    % Se extraen sólo los gradientes con los índices requeridos.
    grad_theta_K_i = grad_shape_function(i,1:2);
    grad_theta_K_j = grad_shape_function(j,1:2);

    % El valor de la función a integrar.
    val_funcion_rigidez = kappa(punto_K) * ...
        dot(grad_theta_K_i, grad_theta_K_j);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function integral_K = forma_lineal(msh, K, f_x_y, i)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que aproxima la forma lineal sobre el simplejo K, dada la 
%   función fuente. Acorde a la cuadratura de orden 3 con 7 puntos 
%   exhibida en la página 360 del libro "Theory and Practice of Finite 
%   Elements" de Ern y Guermond.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   f_x_y (Función): Función fuente del problema.
%   i (int): índice de la función de forma que se le aplica la forma
%       lineal.
% Salida:
%   integral (Float): El valor aproximado de la forma lineal en el simplejo
%       K.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Coordenadas baricéntricas ordenadas según su multiplicidad.
    coor_baric = [1/3 1/3 1/3; 0.5 0.5 0; 1 0 0];
    
    % Se incializan en cero los puntos de Gauss de la cuadratura y después
    % se llenan acorde a la multiplicidad.
    gauss_p = zeros(7,2); 
    % El de multiplicidad 1.
    gauss_p(1,:) = [coor_baric(1,2) coor_baric(1,3)]; 
    % De multiplicidad 3.
    % Los correspondientes a las coordenadas [0.5 0.5 0].
    gauss_p(2,:) = [coor_baric(2,2) coor_baric(2,3)];
    gauss_p(3,:) = [coor_baric(2,1) coor_baric(2,2)]; 
    gauss_p(4,:) = [coor_baric(2,3) coor_baric(2,1)];
    % Los correspondientes a las coordenadas [1 0 0].
    gauss_p(5,:) = [coor_baric(3,2) coor_baric(3,3)];
    gauss_p(6,:) = [coor_baric(3,1) coor_baric(3,2)];
    gauss_p(7,:) = [coor_baric(3,3) coor_baric(3,1)];
    
    s = 0.5; % El área del simplejo de referencia.
    omega =[9*s/20 2*s/15 s/20]; % Los pesos de las 3 variantes.

    integral_K = 0; % Se inicializa en cero la integral.
    % Se suma sobre el número de puntos de Gauss.
    for l = 1:7
        % Para el punto con multiplicidad 1.
        if l == 1 
            integral_K = integral_K + ( omega(1) * ...
                funcion_fuente(msh, K, f_x_y, i, gauss_p(l,:)) );
        % Los demás puntos se consideran según su ordenamiento.
        % Los correspondientes a las coordenadas [0.5 0.5 0].
        elseif l <= 4 
            integral_K = integral_K + ( omega(2) * ...
                funcion_fuente(msh, K, f_x_y, i, gauss_p(l,:)) );
        % Los correspondientes a las coordenadas [1 0 0].
        else
            integral_K = integral_K + ( omega(3) * ...
                funcion_fuente(msh, K, f_x_y, i, gauss_p(l,:)) );
        end
    end
    % Se calcula el Jacobiano de la transformación.
    jacobiano = abs(det(J_matriz(msh, K)));

    % Se utiliza el teorema del cambio de variable para efectuar la forma
    % lineal en el simplejo K.
    integral_K = jacobiano * integral_K;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function integral_K = forma_bilineal(msh, K, kappa, i, j)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que aproxima la forma bilineal sobre el simplejo K, dada la 
%   función kappa. Acorde a la cuadratura de orden 3 con 7 puntos 
%   exhibida en la página 360 del libro "Theory and Practice of Finite 
%   Elements" de Ern y Guermond.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   kappa (Función): Función dada en el problema.
%   i (int): índice de la primera función de forma a la que se le aplica la
%       forma bilineal.
%   j (int): índice de la segunda función de forma a la que se le aplica la
%       forma bilineal.
% Salida:
%   integral (Float): El valor aproximado de la forma bilineal en el 
%       simplejo K.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Coordenadas baricéntricas ordenadas según su multiplicidad.
    coor_baric = [1/3 1/3 1/3; 0.5 0.5 0; 1 0 0];
    
    % Se incializan en cero los puntos de Gauss de la cuadratura y después
    % se llenan acorde a la multiplicidad.
    gauss_p = zeros(7,2); 
    % El de multiplicidad 1.
    gauss_p(1,:) = [coor_baric(1,2) coor_baric(1,3)]; 
    % De multiplicidad 3.
    % Los correspondientes a las coordenadas [0.5 0.5 0].
    gauss_p(2,:) = [coor_baric(2,2) coor_baric(2,3)];
    gauss_p(3,:) = [coor_baric(2,1) coor_baric(2,2)]; 
    gauss_p(4,:) = [coor_baric(2,3) coor_baric(2,1)];
    % Los correspondientes a las coordenadas [1 0 0].
    gauss_p(5,:) = [coor_baric(3,2) coor_baric(3,3)];
    gauss_p(6,:) = [coor_baric(3,1) coor_baric(3,2)];
    gauss_p(7,:) = [coor_baric(3,3) coor_baric(3,1)];
    
    s = 0.5; % El área del simplejo de referencia.
    omega =[9*s/20 2*s/15 s/20]; % Los pesos de las 3 variantes.

    integral_K = 0; % Se incializa en cero la integral.
    % Se suma sobre el número de puntos de Gauss.
    for l=1:7
        % Para el punto con multiplicidad 1.
        if l == 1 
            integral_K = integral_K + ( omega(1) * funcion_rigidez(msh, K, kappa, i, j, gauss_p(l,:)) );
        % Los demás puntos se consideran según su ordenamiento.
        % Los correspondientes a las coordenadas [0.5 0.5 0].
        elseif l <= 4 
            integral_K = integral_K + ( omega(2) * funcion_rigidez(msh, K, kappa, i, j, gauss_p(l,:)) );
        % Los correspondientes a las coordenadas [1 0 0].
        else
            integral_K = integral_K + ( omega(3) * funcion_rigidez(msh, K, kappa, i, j, gauss_p(l,:)) );
        end
    end
    % Se calcula el Jacobiano de la transformación.
    jacobiano = abs(det(J_matriz(msh, K)));

    % Se utiliza el teorema del cambio de variable para efectuar la forma
    % lineal en el simplejo K.
    integral_K = jacobiano * integral_K;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [index_global, A_global, b_global] = ensamble(msh, f_x_y, kappa)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que ensambla la matriz de rigidez y el vector fuente del
%   problema lineal fruto de la discretización del método. La solución de
%   este sistema sólo da los valores de los grados de libertad para los
%   nodos interiores a la malla, pues por ser un problema de Dirichlet,
%   sólo estos importa, ya que los demás son cero por construcción.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   f_x_y (Función): Función fuente el problema.
%   kappa (Función): Función dada en el problema.
% Salida:
%   index_global (Arreglo de booleanos): Vector de conexión entre los
%       índices de los nodos proporcionados por la malla y los índices 
%       acordes con el problema globaal, proporcionado por el algoritmo de
%       ensamble.
%   A_global (Arreglo de floats): Matriz global del problema.
%   b_global (Arreglo de floats): Vector fuente global del problema.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se localizan los nodos que no están en la frontera.
    inodes_bool = ~msh.onodes_bool; 

    % Se crea un sistema de indexado en donde cada nodo que no está en la
    % frontera tiene un índice único.
    % Se inicializan en cero los índices.
    index_global = zeros(msh.nb_nodes,1);
    for i = 1:msh.nb_nodes
        % El índice de cada uno será la suma de los anteriores.
        % Esto se puede realizar porque Gmsh ordena primero los nodos en la
        % frontera y después los interiores, por lo que los primeros nodos
        % siempre tendrán índice cero, y los últimos no.
        index_global(i) = sum(inodes_bool(1:i));
    end

    % El tamaño de la matriz será el índice más alto, que es lo mismo que
    % el número de nodos que no están en la frontera.
    dim_matriz = index_global(msh.nb_nodes);
    
    % Se incializan en ceros la matriz y el vector globales.
    A_global = zeros(dim_matriz, dim_matriz);
    b_global = zeros(dim_matriz, 1);

    % Se itera sobre cada simplejo y sobre cada índice de las funciones de
    % forma. En este caso son 3.
    for K = 1:msh.nb_elems
        for i = 1:3 

            % Si el nodo i es interior, se prosigue.
            if inodes_bool(msh.elems_nodes_conn(K,i)) == 1

                % Se guarda el índice global del nodo i.
                indice_global_i = index_global(msh.elems_nodes_conn(K,i));

                for j = 1:3

                    % Si el nodo j es interior, se prosigue.
                    if inodes_bool(msh.elems_nodes_conn(K,j)) == 1

                        % Se guarda el índice global del nodo j.
                        indice_global_j = ...
                            index_global(msh.elems_nodes_conn(K,j));
    
                        % Se suma la contribución de estos nodos a la 
                        % matriz global.
                        A_global(indice_global_i, indice_global_j) = ...
                            A_global(indice_global_i, indice_global_j)...
                            + forma_bilineal(msh, K, kappa, i, j);
                    end
                end

                % Se suma la contribución de este nodo al vector global.
                b_global(indice_global_i) = ...
                        b_global(indice_global_i) + ...
                        forma_lineal(msh, K, f_x_y, i);
            end
        end
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function dofs = calcular_dofs(msh, f_x_y, kappa)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula los valores aproximados de los grados de libertad
%   del problema.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   f_x_y (Función): Función fuente el problema.
%   kappa (Función): Función dada en el problema.
% Salida:
%   dofs_K (Arreglo de floats): Arreglo que contiene los diferentes valores
%       de los grados de libertad, acomodados por simplejo y por índice.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se ensabla la matriz.
    [index_global, A_global, b_global] = ensamble(msh, f_x_y, kappa);

    % Se resuelve el sistema lineal, calculando así los grados de libertad
    % que no están en la frontera.
    non_zero_dofs = linsolve(A_global, b_global);

    % Se calcula el número de grados de libertad que no están en la
    % frontera.
    n_zero_dofs = msh.nb_nodes - length(find(index_global));

    % Se juntan los valores de todos los grados de libertad. Por la manera
    % en que Gmsh acomoda los nodos, se pueden arregla de manera muy
    % sencilla.
    dofs_global = [zeros(n_zero_dofs, 1); non_zero_dofs];

    % Se inicializa la matriz que acomodará los grados de libertad a
    % conveniencia.
    dofs = zeros(msh.nb_elems,3);
    for K =1:msh.nb_elems
        for i = 1:3
            % Se guardan los grados de libertad por simplejo y por índice.
            dofs(K,i) = dofs_global(msh.elems_nodes_conn(K,i),1);
        end
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function val_interpol = v_interpol_f(msh, K, dofs_K, punto)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor del interpolador dados la función a
%   interpolar y el punto en el que se evalúa.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   dofs_K (Arreglo de floats): El vector de los grados de libertad del 
%       simplejo.
%   punto (Arreglo de 1x2 de floats): Punto en el simplejo K en donde se
%       evalúa el interpolador.
% Salida:
%   val_interpol (Float): El valor del interpolador de la función en el
%       punto.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se hace el producto matricial de la matriz de 1x3 que contiene los
    % grados de libertad con la matriz de 3x1 con los valores de las
    % funciones de forma.
    val_interpol = dofs_K * shape_function_K(msh, K, punto); 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function val_grad_interpol = grad_v_interpol_f(msh, K, dofs_K)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula el valor del gradiente del interpolador dados los 
%   grados de libertad de la función a interpolar.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   dofs_K (Arreglo de floats): El vector de los grados de libertad.
% Salida:
%   val_interpol (Arreglo de 1x2 de floats): El valor del gradiente del 
%       interpolador de la función.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se hace la multiplicación matricial de la matriz de 1x3 que conteiene
    % los grados de libertad y la matriz de 3x2 que contiene los gradientes
    % de las funciones de forma.
    val_grad_interpol = dofs_K * grad_shape_function_K(msh, K);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function funct_L2 = function_L2_error_f(msh, K, f_x_y, dofs_K, punto_gauss)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que se integra sobre el simplejo de referencia para sacar el
%   error en la norma L2 de la función dada y su interpolador.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   f_x_y (Función): Función a interpolar.
%   dofs_K (Arreglo de floats): El vector de los grados de libertad.
%   punto_gauss (Arreglo de 1x2 de floats): Punto de Gauss en el se evalua 
%       la función a integrar.
% Salida:
%   funct_L2 (Float): El valor de la función a integrar
%       en el simplejo de referencia en el punto de Gauss dado.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Como se integra sobre el simplejo de referencia, se hace la
    % transofrmación de coordenadas.
    punto_K = T_K_transf_f(msh, K, punto_gauss);

    % La función que se integra es la composición de la función error al
    % cuadrado y la transformación T_K.
    funct_L2 = (v_interpol_f(msh, K, dofs_K, punto_K) - f_x_y(punto_K) )^2;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function funct_H1 = function_H1_error_f(msh, K, grad_f_x_y, dofs_K, ...
    punto_gauss)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que se integra sobre el simplejo de referencia para sacar el
%   error en la norma H1 de la función dada y su interpolador.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   grad_f_x_y (Función): Gradiente de la función a interpolar.
%   dofs_K (Arreglo de floats): El vector de los grados de libertad.
%   punto_gauss (Arreglo de 1x2 de floats): Punto de Gauss en el que se 
%       evalúa la función a integrar.
% Salida:
%   funct_H1 (Float): El valor de la función a integrar
%       en el simplejo de referencia en el punto de Gauss dado.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Como se integra sobre el simplejo de referencia, se hace la
    % transofrmación de coordenadas.
    punto_K = T_K_transf_f(msh, K, punto_gauss);

    % La función que se integra es la composición de la suma de la 
    % función error al cuadrado y la norma al cuadrado del gradiente de 
    % la función error, y la transformación T_K.
    grad_dif = grad_v_interpol_f(msh, K, dofs_K) - grad_f_x_y(punto_K);
    funct_H1 = dot(grad_dif, grad_dif);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function integral = cuadratura_simplex_ref(msh, K, f, f_x_y, dofs_K)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que aproxima la integral en el simplejo de referencia de una
%   función dada. Acorde a la cuadratura de orden 3 con 7 puntos 
%   exhibida en la página 360 del libro "Theory and Practice of Finite 
%   Elements" de Ern y Guermond.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   K (int): Índice del simplejo en el que se está trabajando.
%   f (Función): Función a la que se le quiere aproximar su integral.
%   f_x_y (Función): Función a interpolar, o su gradiente.
%   dofs_K (Arreglo de floats): El vector de los grados de libertad.
% Salida:
%   integral (Float): El valor aproximado de la integral de la función en
%   el simplejo de referencia.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Coordenadas baricéntricas ordenadas según su multiplicidad.
    coor_baric = [1/3 1/3 1/3; 0.5 0.5 0; 1 0 0];
    
    % Se incializan en cero los puntos de Gauss de la cuadratura y después
    % se llenan acorde a la multiplicidad.
    gauss_p = zeros(7,2); 
    % El de multiplicidad 1.
    gauss_p(1,:) = [coor_baric(1,2) coor_baric(1,3)]; 
    % De multiplicidad 3.
    % Los correspondientes a las coordenadas [0.5 0.5 0].
    gauss_p(2,:) = [coor_baric(2,2) coor_baric(2,3)];
    gauss_p(3,:) = [coor_baric(2,1) coor_baric(2,2)]; 
    gauss_p(4,:) = [coor_baric(2,3) coor_baric(2,1)];
    % Los correspondientes a las coordenadas [1 0 0].
    gauss_p(5,:) = [coor_baric(3,2) coor_baric(3,3)];
    gauss_p(6,:) = [coor_baric(3,1) coor_baric(3,2)];
    gauss_p(7,:) = [coor_baric(3,3) coor_baric(3,1)];
    
    s = 0.5; % El área del simplejo de referencia.
    omega =[9*s/20 2*s/15 s/20]; % Los pesos de las 3 variantes.

    integral = 0; % Se incializa en cero la integral.

    % Se suma sobre el número de puntos de Gauss.
    for l=1:7
        % Para el punto con multiplicidad 1.
        if l == 1 
            integral = integral + ( omega(1) * ...
                f(msh, K, f_x_y, dofs_K, gauss_p(l,:)) );

        % Los demás puntos se consideran según su ordenamiento.
        % Los correspondientes a las coordenadas [0.5 0.5 0].
        elseif l <= 4 
            integral = integral + ( omega(2) * ...
                f(msh, K, f_x_y, dofs_K, gauss_p(l,:)));

        % Los correspondientes a las coordenadas [1 0 0].
        else
            integral = integral + ( omega(3) * ...
                f(msh, K, f_x_y, dofs_K, gauss_p(l,:)));
        end
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function norm = L1_norm_f(msh, f, f_x_y, dofs)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula la integral sobre el dominio (0,1)x(0,1) de una 
%   función dada.
% Entrada: 
%   msh (Diccionario): Estructura mesh.
%   f (Función): Función a la que se le quiere aproximar su integral.
%   f_x_y (Función): Función a interpolar, o su gradiente.
%   dofs_K (Arreglo de floats): Arreglo que tiene todos los grados de
%       libertad de la malla.
% Salida:
%   norm (Float): El valor aproximado de la norma L1 de la función.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    norm = 0; % Se inicializa en cero la norma.
    
    % Se separa la integral sobre el dominio integrales sobre los 
    % simplejos y se aplica el teorema del cambio de variable. Como el 
    % Jacobiano es constante, se saca de la integral.
    for K =1:msh.nb_elems
        jacobiano = abs(det(J_matriz(msh, K))); % Se calcula el Jacobiano.

        % Se leen los grados de libertad del simplejo.
        dofs_K = dofs(K,:); 

        % Se realiza la suma.
        norm = norm + ( jacobiano *...
            cuadratura_simplex_ref(msh, K, f, f_x_y, dofs_K) ); 
    end
    norm = sqrt(norm); % Se finaliza sacando raíz cuadrada.
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [n_refinaciones, h_vec, err_L2, err_rate_L2, err_H1, ...
    err_rate_H1] = calcular_tabla_f(msh_filenames, f, kappa, f_x_y, ...
    grad_f_x_y, function_L2_error, function_H1_error, L1_norm)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que calcula los arreglos necesarios para realizar la tabla de
%   convergencia requerida del problema.
% Entrada: 
%   msh_filenames (Arreglo de cadenas): Arreglo con los nombres de las
%       diferentes refinaciones de simplejos hechas sobre el dominio con
%       Gmsh.
%   f_x_y (Función): Función a interpolar.
%   grad_f_x_y (Función): Gradiente de la función a interpolar.
%   function_L2_error (Función): Función que se integra para luego sacar la
%       norma en L2 del error deseado.
%   function_H1_error (Función): Función que se integra para luego sacar la
%       norma en H1 del error deseado.
%   L1_norm (Función): Función que calcula la norma en L1 de un mapeo dado.
% Salida:
%   h_vec (Arreglo de floats): Vector con la h de cada refinación.
%   err_L2 (Arreglo de floats): Vector con el error en la norma L2.
%   err_rate_L2 (Arreglo de floats): Vector con las tasas de convergencia
%       en L2. 
%   err_H1 (Arreglo de floats): Vector con el error en la norma H1.
%   err_rate_H1 (Arreglo de floats): Vector con las tasas de convergencia
%       en H1.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Se inicializan las estructuras de datos necesarias.
    n_refinaciones = length(msh_filenames); % El número de refinaciones.
    err_L2 = zeros(n_refinaciones,1);
    err_H1 = zeros(n_refinaciones,1);
    h_vec = zeros(n_refinaciones,1);

    % Se inicializan en unos las tasas de convergencia.
    err_rate_L2 = ones(n_refinaciones,1);
    err_rate_H1 = ones(n_refinaciones,1);

    % Se itera sobre el número de iteraciones.
    for i = 1:n_refinaciones
        % Se lee la estructura msh con la función proporcionada.
        msh = read_mesh(msh_filenames(i));

        % Se calcula el h de la refinación con la función proporcionada.
        h_vec(i) = get_h_global(msh);

        % Se calculan los grados de libertad.
        dofs = calcular_dofs(msh, f, kappa);

        % Se calculan los errores.          
        err_L2(i) = L1_norm(msh, function_L2_error, f_x_y, dofs);
        err_H1(i) = L1_norm(msh, function_H1_error, grad_f_x_y, dofs);

        % Para las refinaciones consecuentes, se calculan las tasas.
        if i ~= 1 
            err_rate_L2(i) = log(err_L2(i) / err_L2(i-1)) / log(0.5);
            err_rate_H1(i) = log(err_H1(i) / err_H1(i-1)) / log(0.5);
        end
    end 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function make_table_f(n_refinaciones, h_vec, L2_error_vec, err_rate_L2, ...
    H1_error_vec, err_rate_H1)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Descripción: 
%   Función que crea la tabla y la muestra en la terminal para la
%   resolución del problema.
% Entrada:
%   n_refinaciones: (int): El número de refinaciones.
%   h_vec (Arreglo de floats): Vector con la h de cada refinación.
%   err_L2 (Arreglo de floats): Vector con el error en la norma L2.
%   err_rate_L2 (Arreglo de floats): Vector con las tasas de convergencia
%       en L2. 
%   err_H1 (Arreglo de floats): Vector con el error en la norma H1.
%   err_rate_H1 (Arreglo de floats): Vector con las tasas de convergencia
%       en H1.
% Salida:
%   NONE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % La numeración de las refinaciones.
    refinacion = linspace(1, n_refinaciones, n_refinaciones)';

    % Se crea la tabla.
    tabla = table(refinacion, h_vec,...
        L2_error_vec, err_rate_L2, H1_error_vec,...
        err_rate_H1, 'VariableNames', {'Refinación', ...
        'El h de la refinación',... 
        'Error en la norma L2', 'Tasa de convergencia en la norma L2',... 
        'Error en la seminorma H1',...
        'Tasa de convergencia en la seninorma H1'});

    % Se imprime la tabla en la terminal.
    disp(tabla) 
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%