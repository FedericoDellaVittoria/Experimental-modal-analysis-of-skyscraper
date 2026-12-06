function Gnum_fitting = G_numf(param, omega_capital, rows)
arguments (Input)
    param
    omega_capital
    rows
end

arguments (Output)
    Gnum_fitting
end

w_exp = param(1, 1);
csi_exp = param(2, 1);
A_real = param(3:(3 + rows - 1), 1);
A_imag = param((3 + rows):(3 + rows*2 - 1) , 1);
Rsx_real = param((3 + rows*2):(3 + rows*3 - 1) , 1);
Rsx_imag = param((3 + rows*3):(3 + rows*4 - 1) , 1);
Rdx_real = param((3 + rows*4):(3 + rows*5 - 1) , 1);
Rdx_imag = param((3 + rows*5):(3 + rows*6 - 1) , 1);

Gnum_fitting = zeros(length(omega_capital), rows);
for r = 1:rows
    Gnum_fitting(:, r) = ((A_real(r) + 1i*A_imag(r))*((-(omega_capital.^2) + 2*1i*csi_exp*w_exp*omega_capital + w_exp^2).^-1)).' + ((Rsx_real(r) + 1i*Rsx_imag(r))*(omega_capital.^-2)).' + (Rdx_real(r) + 1i*Rdx_imag(r));
end

end