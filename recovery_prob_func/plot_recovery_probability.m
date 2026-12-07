clear;
close all;
x = 0:0.001:1;

for A_a=[0.01, 0.2, 0.5, 0.8, 0.99]
    for A_c=[0.01, 0.2, 0.5, 0.8, 1]
        B_a=A_a;
        B_c=A_c;

        r_A = recovery_probability(x, A_a, A_c);
        r_B = recovery_probability(x, B_a, B_c);
        plot(x, r_A, 'DisplayName', '\gamma_A');
        hold on
        plot(x, r_B, 'DisplayName', '\gamma_B');
        xlabel('\lambda', 'FontSize', 13, 'FontName', 'Times New Roman');
        ylabel('\gamma_X', 'FontSize', 13, 'FontName', 'Times New Roman');
        legend('Location', 'best', 'FontSize', 13, 'FontName', 'Times New Roman');
        xlim([0 1]);
        ylim([0 1]);
        axis square;

        exportgraphics(gcf, sprintf('A_a_%.2f_A_c_%.2f_B_a_%.2f_B_c_%.2f.jpg', A_a, A_c, B_a, B_c), ...
            'Resolution',600);
        exportgraphics(gcf, sprintf('A_a_%.2f_A_c_%.2f_B_a_%.2f_B_c_%.2f.pdf', A_a, A_c, B_a, B_c), ...
            'Resolution',600,'ContentType','vector');
        close(gcf);
    end
end