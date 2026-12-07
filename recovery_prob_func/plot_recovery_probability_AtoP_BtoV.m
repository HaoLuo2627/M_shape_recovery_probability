clear;
close all;
x = 0:0.001:1;

A_a=0.8;
A_c=0.01;
B_a=A_a;
B_c=A_c;

r_A = recovery_probability(x, A_a, A_c);
r_B = recovery_probability(x, B_a, B_c);
plot(x, r_A, 'DisplayName', '\gamma_P');
hold on
plot(x, r_B, 'DisplayName', '\gamma_V');
xlabel('\lambda', 'FontSize', 13, 'FontName', 'Times New Roman');
ylabel('\gamma_X', 'FontSize', 13, 'FontName', 'Times New Roman');
legend('Location', 'best', 'FontSize', 13, 'FontName', 'Times New Roman');
xlim([0 1]);
ylim([0 1]);
axis square;

exportgraphics(gcf, sprintf('P_a_%.2f_P_c_%.2f_V_a_%.2f_V_c_%.2f.jpg', A_a, A_c, B_a, B_c), ...
    'Resolution',600);
exportgraphics(gcf, sprintf('P_a_%.2f_P_c_%.2f_V_a_%.2f_V_c_%.2f.pdf', A_a, A_c, B_a, B_c), ...
    'Resolution',600,'ContentType','vector');
