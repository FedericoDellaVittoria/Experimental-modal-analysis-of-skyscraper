function res = epsilon(param, omega_capital, rows, Gexp_cut)
arguments (Input)
    param
    omega_capital
    rows
    Gexp_cut
end

arguments (Output)
    res
end

% Compute the numerical FRF from the current parameter values
Gnum_fitting = G_numf(param, omega_capital, rows);

% Compute the complex difference between the experimental and numerical FRFs
diff = Gexp_cut - Gnum_fitting;

% lsqnonlin requires a real-valued column vector of residuals.
% Split the real and imaginary parts of each point so that both are minimized.
res = [real(diff(:)); imag(diff(:))]; 

end


