clc;
clear;
close all;

fprintf('====================================================\n');
fprintf('          BIG-M METHOD OPTIMIZATION SOLVER          \n');
fprintf('====================================================\n\n');

%% --- 1. EXAMPLE PROBLEM SETUP ---
% TO solve this Minimization problem
% Minimize Z = 4x1 + x2
% Subject to:
%   3x1 +  x2  = 3
%   4x1 + 3x2 >= 6
%    x1 + 2x2 <= 4
%   x1, x2 >= 0

% Objective function coefficients
C = [4, 1]; 

% Constraint coefficient matrix (A)
A = [3, 1; 
     4, 3; 
     1, 2];
 
% Right-hand side values (b)
b = [3; 6; 4];

% Constraint Types Array:
% 1 for '<=' 
% 2 for '>='
% 3 for '=='
constraint_types = [3; 2; 1]; 

% Optimization Type: 'max' or 'min'
opt_type = 'min';

fprintf('Running Example Problem...\n');
fprintf('Objective: %s\n', opt_type);

%% --- CALLING THE BIG-M SOLVER ---
returns the optimal variables, optimal Z, and status
[x_opt, Z_opt, status] = BigM_Solver(C, A, b, constraint_types, opt_type);

%% --- 3. DISPLAYING RESULTS ---
if status == 1
    fprintf('\n--- OPTIMAL SOLUTION FOUND ---\n');
    for i = 1:length(x_opt)
        fprintf('  x%d = %.4f\n', i, x_opt(i));
    end
    fprintf('  Optimal Z = %.4f\n', Z_opt);
elseif status == -1
    fprintf('\n--- ERROR: SOLUTION IS UNBOUNDED ---\n');
elseif status == -2
    fprintf('\n--- ERROR: PROBLEM IS INFEASIBLE ---\n');
    fprintf('An artificial variable remains in the basis at a positive level.\n');
end

fprintf('\n====================================================\n');


%% ========================================================================
%  BIG-M SOLVER FUNCTION
% =========================================================================
function [x, Z, status] = BigM_Solver(C, A, b, con_types, opt_type)
    % Convert to column vector if necessary
    if isrow(b), b = b'; end
    if size(C, 1) > 1, C = C'; end
    
    % Handle Minimization by converting to Maximization internally
    is_min = strcmpi(opt_type, 'min');
    if is_min
        C = -C; 
    end
    
    [m, n] = size(A);
    M = 1e6; % The 'Big M' penalty
    
    % Ensure RHS is strictly non-negative
    for i = 1:m
        if b(i) < 0
            A(i, :) = -A(i, :);
            b(i) = -b(i);
            % Flip inequalities
            if con_types(i) == 1
                con_types(i) = 2;
            elseif con_types(i) == 2
                con_types(i) = 1;
            end
        end
    end

    % Initialize components for the Simplex Tableau
    Slack = []; Surplus = []; Artificial = [];
    C_slack = []; C_surplus = []; C_art = [];
    
    BV = zeros(m, 1); % Tracks indices of basic variables
    art_indices = []; % Tracks indices of artificial variables to check feasibility later
    
    var_count = n;
    
    % Build standard form matrices based on constraint types
    for i = 1:m
        if con_types(i) == 1 % '<=' constraint
            var_count = var_count + 1;
            col = zeros(m, 1); col(i) = 1;
            Slack = [Slack, col];
            C_slack = [C_slack, 0];
            BV(i) = var_count; % Slack enters basis
            
        elseif con_types(i) == 2 % '>=' constraint
            var_count = var_count + 1;
            col_sur = zeros(m, 1); col_sur(i) = -1;
            Surplus = [Surplus, col_sur];
            C_surplus = [C_surplus, 0];
            
            var_count = var_count + 1;
            col_art = zeros(m, 1); col_art(i) = 1;
            Artificial = [Artificial, col_art];
            C_art = [C_art, -M]; % -M penalty for Max problem
            BV(i) = var_count; % Artificial enters basis
            art_indices = [art_indices, var_count];
            
        elseif con_types(i) == 3 % '==' constraint
            var_count = var_count + 1;
            col_art = zeros(m, 1); col_art(i) = 1;
            Artificial = [Artificial, col_art];
            C_art = [C_art, -M]; % -M penalty for Max problem
            BV(i) = var_count; % Artificial enters basis
            art_indices = [art_indices, var_count];
        end
    end
    
    % Assemble the full system
    A_full = [A, Slack, Surplus, Artificial];
    C_full = [C, C_slack, C_surplus, C_art];
    
    % Calculate initial Z_j - C_j row
    Cb = C_full(BV);
    Z_row = Cb * A_full - C_full;
    Z_val = Cb * b;
    
    % Construct initial Tableau
    % Columns: [x_vars, slacks, surplus, artificial, RHS]
    Tableau = [A_full, b; Z_row, Z_val];
    
    % Simplex Algorithm Iterations
    max_iter = 1000; % Fail-safe loop limit
    status = 0; % 0 = running, 1 = optimal, -1 = unbounded, -2 = infeasible
    
    for iter = 1:max_iter
        % 1. Check Optimality Condition: All (Zj - Cj) >= 0 for Max problem
        Z_row = Tableau(end, 1:end-1);
        if all(Z_row >= -1e-6)
            status = 1; % Optimal
            break;
        end
        
        % 2. Find entering variable (most negative value in Z-row)
        [~, entering_col] = min(Z_row);
        
        % 3. Find leaving variable (Minimum Ratio Test)
        pivot_col = Tableau(1:m, entering_col);
        rhs = Tableau(1:m, end);
        ratios = inf(m, 1);
        
        for i = 1:m
            if pivot_col(i) > 1e-6 % Only consider positive elements
                ratios(i) = rhs(i) / pivot_col(i);
            end
        end
        
        % Check for unboundedness
        if all(isinf(ratios))
            status = -1; % Unbounded
            break;
        end
        
        % Row with the smallest positive ratio leaves
        [~, leaving_row] = min(ratios);
        
        % 4. Update Basis Variables tracking
        BV(leaving_row) = entering_col;
        
        % 5. Perform Row Operations (Pivoting)
        pivot_val = Tableau(leaving_row, entering_col);
        Tableau(leaving_row, :) = Tableau(leaving_row, :) / pivot_val; % Normalize pivot row
        
        for i = 1:m+1
            if i ~= leaving_row
                multiplier = Tableau(i, entering_col);
                Tableau(i, :) = Tableau(i, :) - multiplier * Tableau(leaving_row, :);
            end
        end
    end
    
    % --- Post-Processing & Extracting Solutions ---
    x = zeros(n, 1);
    for i = 1:m
        if BV(i) <= n % If original decision variable is in the basis
            x(BV(i)) = Tableau(i, end);
        end
    end
    
    Z = Tableau(end, end);
    
    % Check for Infeasibility: 
    % If optimal but an artificial variable is in the basis with a positive value
    if status == 1
        for i = 1:m
            if ismember(BV(i), art_indices) && Tableau(i, end) > 1e-4
                status = -2; % Infeasible
                break;
            end
        end
    end
    
    % Revert Z back if the original problem was Minimization
    if is_min && status == 1
        Z = -Z;
    end
end
