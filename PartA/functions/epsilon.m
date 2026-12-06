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

% Calcola la FRF numerica basata sui parametri attuali
Gnum_fitting = G_numf(param, omega_capital, rows);

% Calcola la differenza complessa tra sperimentale e numerico
diff = Gexp_cut - Gnum_fitting;

% lsqnonlin richiede un vettore colonna di valori reali.
% Separiamo parte reale e immaginaria di ogni punto per minimizzarli entrambi.
res = [real(diff(:)); imag(diff(:))]; 

end


