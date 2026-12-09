
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <map>
#include <cmath>
#include <iomanip>
#include <stdexcept>

// Radial coordinate transformation
double calculate_radius(double eta, double radius,
                        double a, double p)
{
    return radius * std::exp(
        std::pow(eta + a, p) - std::pow(a, p)
    );
}

int main(int argc, char* argv[])
{
    // 1. Check command-line input
    if (argc != 2)
    {
        std::cerr << "Usage: ./cylinder_mesh mesh.cfg\n";
        return 1;
    }

    // 2. Open configuration file
    std::ifstream config_file(argv[1]);

    if (!config_file)
    {
        std::cerr << "ERROR: Cannot open configuration file.\n";
        return 1;
    }

    // 3. Read configuration parameters
    std::map<std::string, std::string> params;
    std::string line;

    while (std::getline(config_file, line))
    {
        std::istringstream stream(line);
        std::string key, equals, value;

        if (!(stream >> key) || key[0] == '#')
            continue;

        if (!(stream >> equals >> value) || equals != "=")
        {
            std::cerr << "ERROR: Invalid line: " << line << '\n';
            return 1;
        }

        params[key] = value;
    }

    // 4. Convert text to numerical values
    int Ni, Nj;
    double radius, a, p, first_spacing;

    try
    {
        Ni = std::stoi(params.at("Ni"));
        Nj = std::stoi(params.at("Nj"));
        radius = std::stod(params.at("radius"));
        a = std::stod(params.at("a"));
        p = std::stod(params.at("p"));
        first_spacing =
            std::stod(params.at("first_radial_spacing"));
    }
    catch (const std::exception& e)
    {
        std::cerr << "ERROR: Invalid configuration: "
                  << e.what() << '\n';
        return 1;
    }

    if (Ni < 3 || Nj < 2 || radius <= 0.0 ||
        a <= 0.0 || p <= 0.0 || first_spacing <= 0.0)
    {
        std::cerr << "ERROR: Invalid mesh parameters.\n";
        return 1;
    }

    // 5. Compute computational spacing
    const double pi = std::acos(-1.0);

    const double deta = std::pow(
        std::log((radius + first_spacing) / radius)
            + std::pow(a, p),
        1.0 / p
    ) - a;

    if (!std::isfinite(deta) || deta <= 0.0)
    {
        std::cerr << "ERROR: Invalid radial spacing.\n";
        return 1;
    }

    // 6. Open output file
    std::ofstream mesh_file("cylinder_mesh.csv");

    if (!mesh_file)
    {
        std::cerr << "ERROR: Cannot create mesh output.\n";
        return 1;
    }

    mesh_file << std::setprecision(17);
    mesh_file << "i,j,x,y\n";

    // 7. Generate the mesh
    double min_jacobian = 0.0;
    double max_jacobian = 0.0;

    for (int j = 0; j < Nj; ++j)
    {
        const double eta = j * deta;
        const double r = calculate_radius(eta, radius, a, p);

        const double dr_deta =
            r * p * std::pow(eta + a, p - 1.0);

        const double J = -2.0 * pi * r * dr_deta;

        if (j == 0)
            min_jacobian = max_jacobian = J;

        if (J < min_jacobian) min_jacobian = J;
        if (J > max_jacobian) max_jacobian = J;

        for (int i = 0; i < Ni; ++i)
        {
            const double xi =
                static_cast<double>(i) / Ni;

            const double theta = 2.0 * pi * xi;

            const double x = r * std::cos(theta);
            const double y = r * std::sin(theta);

            mesh_file << i << "," << j << ","
                      << x << "," << y << "\n";
        }
    }

    mesh_file.close();

    // 8. Report mesh information
    const double outer_radius =
        calculate_radius((Nj - 1) * deta, radius, a, p);

    const double actual_first_spacing =
        calculate_radius(deta, radius, a, p) - radius;

    std::cout << std::setprecision(12);
    std::cout << "Mesh generation completed\n";
    std::cout << "Ni = " << Ni << '\n';
    std::cout << "Nj = " << Nj << '\n';
    std::cout << "Total points = " << Ni * Nj << '\n';
    std::cout << "Cylinder radius = " << radius << '\n';
    std::cout << "First radial spacing = "
              << actual_first_spacing << '\n';
    std::cout << "Outer radius = " << outer_radius << '\n';
    std::cout << "Jacobian range = "
              << min_jacobian << " to "
              << max_jacobian << '\n';
    std::cout << "Output: cylinder_mesh.csv\n";

    return 0;
}
