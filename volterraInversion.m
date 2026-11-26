function intMemkernel = volterraInversion(vacf, dt, mass)

    steps = length(vacf);
    intMemkernel = zeros(steps,1);

    for i=2:steps
        intMemkernel(i) = get_gi(intMemkernel,vacf, dt, i, mass);
        if i == length(intMemkernel)
            intMemkernel(i) = 0.25 * ( intMemkernel(i-1) + 3 * intMemkernel(i) );
        else
            g2 = get_gi(intMemkernel, vacf, dt, i+1, mass);
            intMemkernel(i) = 0.2 * ( intMemkernel(i-1) + 3 * intMemkernel(i) + g2 );
        end
    end

end

function g_i = get_gi(g, vacf, dt, index, mass)

    val_sum = 0;
    for j=2:index-1
        val_sum = val_sum + g(j) * vacf(index-j) / vacf(1);
    end
    
    g_i = (mass - vacf(index) / vacf(1)) * 2 / dt - 2 * val_sum;
end


