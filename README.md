function putzer_exponencial1()
% Gabriel  Huaraca Pardo 2026
    % PUTZER_EXPONENCIAL - Algoritmo de Putzer para calcular e^(At)
    % de cualquier matriz cuadrada A.
    % Autovalores ordenados del ULTIMO al PRIMERO
    % Incluye simplificacion con formula de De Moivre (parte real)
    % Y comparacion con la factorizacion principal para elegir la forma mas simple.
    %
    % Uso: Ejecutar putzer_exponencial() en la consola de MATLAB
    
    clc;
    fprintf('========================================\n');
    fprintf('  ALGORITMO DE PUTZER\n');
    fprintf('  Calculo de e^(At)\n');
    fprintf('  (Autovalores: ultimo -> primero)\n');
    fprintf('  Gabriel Huaraca Pardo\n');
    fprintf('========================================\n\n');
    
    % Solicitar dimension de la matriz
    n = input('Ingrese el tamano de la matriz cuadrada (n x n): ');
    
    if ~isscalar(n) || n < 1 || n ~= floor(n)
        error('El tamano debe ser un numero entero positivo.');
    end
    
    % Ingresar la matriz elemento por elemento
    fprintf('\nIngrese los elementos de la matriz A (%dx%d):\n', n, n);
    A = zeros(n, n);
    
    for i = 1:n
        for j = 1:n
            prompt = sprintf('  A(%d,%d) = ', i, j);
            A(i,j) = input(prompt);
        end
    end
    syms x
    fprintf('\n--- MATRIZ INGRESADA A ---\n');
    disp(A);
    I2=eye(n);
     fprintf('El polinomio caracteristico es:\n');
     det(x*I2-A)
    % Declarar variables simbolicas
    syms t s real 
    
    % ================================
    % 1. AUTOVALORES DE A (INVERTIDOS)
    % ================================
    fprintf('\n========================================\n');
    fprintf('  1. AUTOVALORES DE A (INVERTIDOS)\n');
    fprintf('========================================\n');
    
    A_sym = sym(A);
    eigenvalues_sym = eig(A_sym);
    
    % INVERTIR ORDEN: del ultimo al primero
    eigenvalues_sym = flip(eigenvalues_sym);
    
    fprintf('\nAutovalores originales de A:\n');
    eigen_orig = eig(A_sym);
    for i = 1:n
        fprintf('  lambda_orig_%d = ', i);
        disp(eigen_orig(i));
    end
    
    fprintf('\nAutovalores REORDENADOS (ultimo -> primero):\n');
    for i = 1:n
        fprintf('  lambda_%d = ', i);
        disp(eigenvalues_sym(i));
    end
    
    lambda = eigenvalues_sym;
    
    % ================================
    % 2. MATRICES P_k (version simbolica)
    % ================================
    fprintf('\n========================================\n');
    fprintf('  2. ALGORITMO DE PUTZER\n');
    fprintf('========================================\n');
    
    I_sym = sym(eye(n));
    P = cell(n, 1);
    P{1} = I_sym;  % P_0 = I
    
    fprintf('\n--- Calculo de matrices P_k ---\n');
    fprintf('P_0 = I =\n');
    disp(P{1});
    
    for k = 1:(n-1)
        P{k+1} = (A_sym - lambda(k)*I_sym) * P{k};
        P{k+1} = simplify(P{k+1});
        fprintf('\nP_%d = (A - lambda_%d*I) * P_%d =\n', k, k, k-1);
        disp(P{k+1});
    end
    
    % ================================
    % 3. RESOLVER r_k(t) POR FORMULA INTEGRAL
    % ================================
    fprintf('\n========================================\n');
    fprintf('  3. RESOLUCION DE r_k(t)\n');
    fprintf('========================================\n');
    
    r_sol = cell(n, 1);
    r_sol{1} = exp(lambda(1) * t);
    
    fprintf('\nr_1(t) = ');
    disp(r_sol{1});
    
    for k = 2:n
        integrand = exp(-lambda(k) * s) * subs(r_sol{k-1}, t, s);
        integral_val = int(integrand, s, 0, t);
        r_sol{k} = exp(lambda(k) * t) * integral_val;
        r_sol{k} = simplify(r_sol{k});
        
        fprintf('\nr_%d(t) = ', k);
        disp(r_sol{k});
    end
    
    % ================================
    % 4. CONSTRUIR e^(At)
    % ================================
    fprintf('\n========================================\n');
    fprintf('  4. EXPONENCIAL e^(At)\n');
    fprintf('========================================\n');
    
    expAt = sym(zeros(n));
    
    fprintf('\nConstruyendo e^(At) = sum r_{k+1}(t) * P_k:\n\n');
    
    for k = 0:(n-1)
        term = r_sol{k+1} * P{k+1};
        fprintf('Termino %d: r_%d(t) * P_%d =\n', k+1, k+1, k);
        disp(term);
        expAt = expAt + term;
    end
    
    fprintf('\n--- RESULTADO FINAL: e^(At) (forma original) ---\n');
    disp(expAt);
    
    expAt_simplified = simplify(expAt);
    fprintf('\nForma simplificada de e^(At):\n');
    disp(expAt_simplified);
    
    % ============================================
    % APLICAR FORMULA DE DE MOIVRE (conversion a real)
    % ============================================
    fprintf('\n========================================\n');
    fprintf(' 5. APLICANDO FORMULA DE DE MOIVRE\n');
    fprintf('========================================\n');

    expAt_real = simplify(rewrite(expAt_simplified, 'sincos'), 'Criterion', 'preferReal');
    expAt_real = simplify(expand(expAt_real), 'Steps', 100);
    expAt_real = real(expAt_real);   % Elimina residuos imaginarios

    fprintf('\ne^(At) simplificada con De Moivre (expresion real):\n');
    disp(expAt_real);

    % Guardar la forma de De Moivre como principal
    forma_de_moivre = expAt_real;
    

    % ============================================
    % NUEVA SECCION: CONVERGENCIA ABSOLUTA DE LA SOLUCION
    % ============================================
    fprintf('\n========================================\n');
    fprintf(' 6. ANALISIS DE CONVERGENCIA ABSOLUTA\n');
    fprintf('  (Estabilidad asintotica usando autovalores y normas)\n');
    fprintf('========================================\n');

    % Nota teorica:
    fprintf('\n--- Nota teorica ---\n');
    fprintf('La serie exponencial e^(At) = sum_{k=0}^{∞} (A^k t^k)/k! converge\n');
    fprintf('absolutamente para toda matriz A y para todo t finito.\n');
    fprintf('Sin embargo, el comportamiento cuando t → ∞ depende de los autovalores.\n\n');

    % Obtener autovalores numericos (si es posible)
    try
        lambda_num = double(eig(A_sym));
        % Calcular partes reales
        real_parts = real(lambda_num);
        max_real = max(real_parts);
        min_real = min(real_parts);

        fprintf('--- Analisis espectral ---\n');
        fprintf('Autovalores numericos aproximados:\n');
        disp(lambda_num);
        fprintf('Maxima parte real: %g\n', max_real);
        fprintf('Minima parte real: %g\n', min_real);

        if max_real < 0
            fprintf('\n>>> CONCLUSION: La solucion es ABSOLUTAMENTE CONVERGENTE a cero\n');
            fprintf('    cuando t → ∞ (sistema asintoticamente estable). <<<\n');
        elseif max_real > 0
            fprintf('\n>>> CONCLUSION: La solucion NO converge a cero; diverge\n');
            fprintf('    (o crece sin cota) cuando t → ∞ (sistema inestable). <<<\n');
        else
            % max_real == 0
            if all(real_parts <= 0)
                fprintf('\n>>> CONCLUSION: La solucion es ACOTADA pero NO necesariamente\n');
                fprintf('    converge a cero (estabilidad marginal). <<<\n');
                if any(real_parts == 0)
                    fprintf('    Existen autovalores en el eje imaginario.\n');
                end
            else
                fprintf('\n>>> CONCLUSION: La solucion NO converge a cero (inestable). <<<\n');
            end
        end

        % Radio espectral
        rho = max(abs(lambda_num));
        fprintf('\nRadio espectral de A: %g\n', rho);

    catch ME
        fprintf('\nNo se pudieron obtener autovalores numericos exactos.\n');
        fprintf('Analisis simbolico de la parte real:\n');
        for i = 1:n
            lam_str = char(lambda(i));
            fprintf('  lambda_%d = %s\n', i, lam_str);
        end
        fprintf('\nPara determinar convergencia, examine el signo de las partes reales.\n');
    end

    % Normas matriciales
    fprintf('\n--- Normas matriciales (valores numericos) ---\n');
    try
        A_num = double(A);
        norm_1 = norm(A_num, 1);
        norm_inf = norm(A_num, inf);
        norm_frob = norm(A_num, 'fro');
        fprintf('Normas de la matriz A:\n');
        fprintf('  1-norma   = %g\n', norm_1);
        fprintf('  ∞-norma   = %g\n', norm_inf);
        fprintf('  Norma Frobenius = %g\n', norm_frob);

        % Evaluar e^(At) en t=1 numericamente
        expA_num = expm(A_num);
        fprintf('\nNormas de e^(A) (t=1):\n');
        fprintf('  1-norma   = %g\n', norm(expA_num, 1));
        fprintf('  ∞-norma   = %g\n', norm(expA_num, inf));
        fprintf('  Norma Frobenius = %g\n', norm(expA_num, 'fro'));
    catch
        fprintf('No se pudieron calcular normas numericas (posible simbolismo).\n');
    end

    fprintf('\n--- Interpretacion final ---\n');
    fprintf('La convergencia absoluta de la serie exponencial esta garantizada.\n');
    fprintf('El analisis anterior se refiere a la estabilidad de la solucion cuando t → ∞.\n');




    % ================================
    % 5. VERIFICACIONES (opcional)
    % ================================
    fprintf('\n========================================\n');
    fprintf('  7. VERIFICACIONES (omitidas para brevedad)\n');
    fprintf('========================================\n');
    % (Se pueden añadir verificaciones si se desea)
    
    % ================================
    % 6. FACTORIZACION PRINCIPAL (mejorada)
    % ================================
    fprintf('\n========================================\n');
    fprintf('  8. FACTORIZACION PRINCIPAL\n');
    fprintf('========================================\n');

    % Determinar autovalor con mayor parte real (dominante)
    lambda_numeric = double(lambda);
    partes_reales = real(lambda_numeric);
    [~, idx_max] = max(partes_reales);
    lam_principal = lambda(idx_max);
    
    factor_principal = exp(lam_principal * t);
    Q_principal = simplify(forma_de_moivre / factor_principal, 'Steps', 100);
    
    fprintf('\nAutovalor dominante: lambda_%d = %s\n', idx_max, char(lam_principal));
    fprintf('Factorizando e^(At) = e^(%s * t) * Q(t)\n\n', char(lam_principal));
    fprintf('Q(t) =\n');
    disp(Q_principal);
    
    % Reconstruir la forma factorizada (por si hubiera simplificacion adicional)
    forma_factorizada = simplify(factor_principal * Q_principal, 'Steps', 100);
    
    % ================================
    % 7. COMPARACION Y SELECCION DE LA FORMA MAS SIMPLE
    % ================================
    fprintf('\n========================================\n');
    fprintf('  9. COMPARACION DE REPRESENTACIONES\n');
    fprintf('========================================\n');
    
    % Convertir a cadenas para medir complejidad
    str_moivre = char(forma_de_moivre);
    str_factor = char(forma_factorizada);
    len_moivre = length(str_moivre);
    len_factor = length(str_factor);
    
    fprintf('\nLongitud (numero de caracteres) de cada forma:\n');
    fprintf('  Forma de De Moivre (real) : %d\n', len_moivre);
    fprintf('  Forma factorizada principal: %d\n', len_factor);
    
    if len_moivre <= len_factor
        mejor_forma = forma_de_moivre;
        fprintf('\n>>> La forma DE MOIVRE es mas simple. <<<\n');
    else
        mejor_forma = forma_factorizada;
        fprintf('\n>>> La forma FACTORIZADA es mas simple. <<<\n');
    end
    
    fprintf('\n--- MEJOR EXPRESION DE e^(At) ---\n');
    disp(mejor_forma);
    
    % Opcional: preguntar si desea ver la otra representacion
    respuesta = input('\n¿Desea ver la otra representacion? (s/n): ', 's');
    if lower(respuesta) == 's'
        if len_moivre <= len_factor
            fprintf('\n--- Forma FACTORIZADA (no seleccionada) ---\n');
            disp(forma_factorizada);
        else
            fprintf('\n--- Forma DE MOIVRE (no seleccionada) ---\n');
            disp(forma_de_moivre);
        end
    end
    
    fprintf('\n--- FIN DEL PROGRAMA ---\n');
end
