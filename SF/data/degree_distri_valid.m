clear;close all;

A_a = 0.01;
A_c = 0.01;
v = 4;

B_a = A_a;
B_c = A_c;

data_folder = sprintf('A_a_%.2f_A_c_%.2f_B_a_%.2f_B_c_%.2f_v_%.2f', A_a, A_c, B_a, B_c, v);
A_degree_distri = load(fullfile(data_folder, sprintf('SF_A_degree_distribution_A_a_%.2f_A_c_%.2f_B_a_%.2f_B_c_%.2f_v_%.2f.txt', A_a, A_c, B_a, B_c, v)));
B_degree_distri = load(fullfile(data_folder, sprintf('SF_B_degree_distribution_A_a_%.2f_A_c_%.2f_B_a_%.2f_B_c_%.2f_v_%.2f.txt', A_a, A_c, B_a, B_c, v)));

A_degree_list = A_degree_distri(:,1);
A_degree_prob = A_degree_distri(:,2);
A_theoretical = A_degree_list .^ (-v) / sum(A_degree_list .^ (-v));

B_degree_list = B_degree_distri(:,1);
B_degree_prob = B_degree_distri(:,2);
B_theoretical = B_degree_list .^ (-v) / sum(B_degree_list .^ (-v));

subplot(2,2,1)
bar(A_degree_list, A_degree_prob, 'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'k', 'DisplayName', 'A frequency');
hold on;
plot(A_degree_list, A_theoretical, 'r--', 'LineWidth', 1.5, 'DisplayName', 'A theoretical');
legend("show");
xlabel('Degree (k)', "FontName", "Times New Roman", "FontSize", 13);
ylabel('Probability', "FontName", "Times New Roman", "FontSize", 13);
title('A degree distribution', "FontName", "Times New Roman", "FontSize", 13);

subplot(2,2,2)
loglog(A_degree_list, A_degree_prob, 'o', 'LineWidth', 1, 'DisplayName', 'A frequency');
hold on;
loglog(A_degree_list, A_theoretical, 'r--', 'LineWidth', 1.5, 'DisplayName', 'A theoretical');
legend("show");
xlabel('Degree (k)', "FontName", "Times New Roman", "FontSize", 13);
ylabel('Probability', "FontName", "Times New Roman", "FontSize", 13);
title('A degree distribution (log-log)', "FontName", "Times New Roman", "FontSize", 13);

subplot(2,2,3)
bar(B_degree_list, B_degree_prob, 'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'k', 'DisplayName', 'B frequency');
hold on;
plot(B_degree_list, B_theoretical, 'r--', 'LineWidth', 1.5, 'DisplayName', 'B theoretical');
legend("show");
xlabel('Degree (k)', "FontName", "Times New Roman", "FontSize", 13);
ylabel('Probability', "FontName", "Times New Roman", "FontSize", 13);
title('B degree distribution', "FontName", "Times New Roman", "FontSize", 13);

subplot(2,2,4)
loglog(B_degree_list, B_degree_prob, 'o', 'LineWidth', 1, 'DisplayName', 'B frequency');
hold on;
loglog(B_degree_list, B_theoretical, 'r--', 'LineWidth', 1.5, 'DisplayName', 'B theoretical');
legend("show");
xlabel('Degree (k)', "FontName", "Times New Roman", "FontSize", 13);
ylabel('Probability', "FontName", "Times New Roman", "FontSize", 13);
title('B degree distribution (log-log)', "FontName", "Times New Roman", "FontSize", 13);

result_folder = 'Degree_Distribution';
% 检查如果结果文件夹不存在则创建
if ~isfolder(result_folder)
    mkdir(result_folder);
end

savefig(fullfile(result_folder, sprintf('Degree_Distribution_A_a_%.2f_A_c_%.2f_B_a_%.2f_B_c_%.2f_v_%.2f.fig', A_a, A_c, B_a, B_c, v)));
exportgraphics(gcf, fullfile(result_folder, sprintf('Degree_Distribution_A_a_%.2f_A_c_%.2f_B_a_%.2f_B_c_%.2f_v_%.2f.jpg', A_a, A_c, B_a, B_c, v)), 'Resolution', 300);
