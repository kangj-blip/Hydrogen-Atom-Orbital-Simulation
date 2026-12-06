#include <iostream>
#include <vector>
#include <numbers>
#include <complex>
#include <stdexcept>
#include <random>
#include <algorithm>
#include <numeric>
#include <functional>
#include <GL/glew.h>
#include <GLFW/glfw3.h>
#include <glm/glm.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/gtc/type_ptr.hpp>

// Refer to https://faculty.washington.edu/seattle/physics227/reading/reading-26-27.pdf
// for a VERY good explanation of my code here.
int WINDOW_WIDTH = 800;
int WINDOW_HEIGHT = 600;

float PI = 3.14159265f;
float a0 = 1.0f;

int NUM_PARTICLES = 100000;
int set_n = 5;
int set_l = 1;
int set_m = 0;

// -- QUALITY OF LIFE --
glm::vec3 sphericalToCartesian(float radius, float theta, float phi) {
	float x = radius * sin(theta) * cos(phi);
	float y = radius * cos(theta);
	float z = radius * sin(theta) * sin(phi);

	return glm::vec3(x, y, z);
}

// Laguerre and Legendre function
double assocLaguerre(int j, int k, double rho) {
	if (j == 0) return 1.0;
	if (j == 1) return 1.0 + k - rho;

	double L0 = 1.0;
	double L1 = 1.0 + k - rho;
	double Ln = 0.0;

	for (int i = 2; i <= j; ++i) {
		Ln = ((2 * i - 1 + k - rho) * L1 - (i - 1 + k) * L0) / i;
		L0 = L1;
		L1 = Ln;
	}
	return L1;
}
double assocLegendre(int l, int m, float x) {
	if (m > l) return 0.0;

	double pmm = 1.0;
	if (m > 0) {
		double somx2 = std::sqrt((1.0 - x) * (1.0 + x));
		double fact = 1.0;
		for (int i = 1; i <= m; ++i) {
			pmm *= -fact * somx2;
			fact += 2.0;
		}
	}
	if (l == m) return pmm;

	double pmmp1 = x * (2 * m + 1) * pmm;
	if (l == m + 1) return pmmp1;

	double pll = 0.0;
	for (int ll = m + 2; ll <= l; ++ll) {
		pll = (x * (2 * ll - 1) * pmmp1 - (ll + m - 1) * pmm) / (ll - m);
		pmm = pmmp1;
		pmmp1 = pll;
	}
	return pll;
}



// -- STRUCTS --
double findRadial(int n, int l, float r) {
	double rho = (2.0 * r) / (n * a0);

	int k = 2 * l + 1;
	int j = n - l - 1;

	double laguerre = assocLaguerre(j, k, rho);

	double norm = sqrt( pow((2.0 / (n * a0)), 3) * ( std::tgamma(j + 1) / ( 2 * n * std::tgamma(n + l + 1) ) ) );
	double radial = norm * exp(-rho / 2.0) * pow(rho, l) * laguerre;

	return radial;
}
std::complex<double> findAngular(int l, int m, float theta, float phi) {
	int abs_m = std::abs(m);
	int k = 2 * l + 1;
	float x = cos(theta);

	double legendre = assocLegendre(l, abs_m, x);

	double norm = sqrt( (k * std::tgamma(l - abs_m + 1) ) / ( 4 * PI * std::tgamma(l + abs_m + 1) ) );
	std::complex<double> angular = norm * legendre * std::exp(std::complex<double>(0.0, m * phi));

	if (m < 0 && abs_m % 2 == 1) {
		angular = -angular;
	}
	return angular;
}

struct Particle {
	glm::vec3 PARTICLE_POSITION;

};


struct Probability_Distribution {
	std::vector<double> possible_values;
	std::vector<double> CDF;

	void build(double min_value, double max_value, int num_interval, const std::function<double(double)>& PDF) {
		possible_values.resize(num_interval + 1);
		CDF.resize(num_interval + 1);

		double dx = (max_value - min_value) / num_interval;

		for (int i = 0; i <= num_interval; ++i) {
			possible_values[i] = min_value + i * dx;
		}
		CDF[0] = 0.0;
		double previous = PDF(possible_values[0]);

		for (int i = 1; i <= num_interval; ++i) {
			double current = PDF(possible_values[i]);
			CDF[i] = CDF[i - 1] + 0.5 * (previous + current) * dx;
			previous = current;
		}
		double total = CDF.back();
		if (total <= 0.0) {
			throw std::runtime_error("invalid probability distribution\n");
		}
		for (double& value : CDF) {
			value /= total;
		}
	}
	double sample(double u) const {
		auto it = std::lower_bound(CDF.begin(), CDF.end(), u);
		if (it == CDF.begin()) {
			return possible_values.front();
		}
		if (it == CDF.end()) {
			return possible_values.back();
		}
		int i = static_cast<int>(it - CDF.begin());
		double t = (u - CDF[i - 1]) / (CDF[i] - CDF[i - 1]);

		return possible_values[i - 1] + t * (possible_values[i] - possible_values[i - 1]);
	}
};
struct Atom {
	int n;
	int l;
	int m;

	std::vector<Particle> particles;

	Probability_Distribution dist_radial;
	Probability_Distribution dist_angular;

	std::mt19937 rng{std::random_device{}()};
	std::uniform_real_distribution<double> uniform{0.0, 1.0};

	void generateParticles();
	void buildParticleDistribution();

	double random() {
		return uniform(rng);
	}
};
void Atom::buildParticleDistribution() {
	if (n < 1 || l < 0 || l >= n || std::abs(m) > l)
		throw std::invalid_argument("invalid particle distribution\n");
	double rMax = 20.0 * n * n * a0;

	dist_radial.build(0.0, rMax, 12000, [this](double r) {
		double R = findRadial(n, l, r);
		return r * r * R * R;
	});

	dist_angular.build(-1.0, 1.0, 4096, [this](double mu) {
		double theta = acos(glm::clamp(mu, -1.0, 1.0));
		auto Y = findAngular(l, m, theta, 0.0);

		return std::norm(Y);
	});
}
void Atom::generateParticles() {
	particles.clear();

	buildParticleDistribution();
	particles.reserve(NUM_PARTICLES);

	for (int i = 0; i < NUM_PARTICLES; ++i) {
		double r = dist_radial.sample(random());
		double mu = dist_angular.sample(random());
		double theta = acos(glm::clamp(mu, -1.0, 1.0));
		double phi = 2.0 * PI * random();

		Particle p;
		p.PARTICLE_POSITION = glm::vec3(
			r * sin(theta) * cos(phi),
			r * cos(theta),
			r * sin(theta) * sin(phi)
		);

		particles.push_back(p);
	}

}
const char* vsSrc =
	"#version 330 core\n"
	"layout(location=0) in vec3 p;\n"
	"layout(location=1) in vec3 c;\n"
	"out vec3 vC;\n"
	"uniform mat4 mvp;\n"
	"void main(){\n"
	"    vC=c;\n"
	"    gl_Position=mvp*vec4(p,1.0);\n"
	"    gl_PointSize=5.0;\n"
	"}\n";

const char* fsSrc =
	"#version 330 core\n"
	"in vec3 vC;\n"
	"out vec4 F;\n"
	"void main(){\n"
	"    F=vec4(vC,1.0);\n"
	"}\n";
const char* particleFS =
	"#version 330 core\n"
	"out vec4 F;\n"
	"void main(){\n"
	"    F=vec4(0.2,0.8,1.0,1.0);\n"
	"}\n";

unsigned int particleVAO = 0;
unsigned int particleVBO = 0;
void initParticles(const std::vector<Particle>& particles) {
	std::vector<glm::vec3> positions;

	positions.reserve(particles.size());

	for (const Particle& p : particles) {
		positions.push_back(p.PARTICLE_POSITION);
	}

	glGenVertexArrays(1, &particleVAO);
	glGenBuffers(1, &particleVBO);

	glBindVertexArray(particleVAO);

	glBindBuffer(GL_ARRAY_BUFFER, particleVBO);

	glBufferData(
		GL_ARRAY_BUFFER,
		positions.size() * sizeof(glm::vec3),
		positions.data(),
		GL_STATIC_DRAW
	);

	glVertexAttribPointer(
		0, 3, GL_FLOAT, GL_FALSE,
		sizeof(glm::vec3), (void*)0
	);

	glEnableVertexAttribArray(0);

	glBindVertexArray(0);
}
void drawParticles(int particleCount) {
	glEnable(GL_PROGRAM_POINT_SIZE);

	glBindVertexArray(particleVAO);

	glDrawArrays(GL_POINTS, 0, particleCount);

	glBindVertexArray(0);
}
void cleanupParticles() {
	glDeleteVertexArrays(1, &particleVAO);
	glDeleteBuffers(1, &particleVBO);
}

// -- GRID --
unsigned int gridVAO = 0;
unsigned int gridVBO = 0;
int gridVertexCount = 0;

void addGridLine(std::vector<float> &data,
	float x1, float y1, float z1,
	float x2, float y2, float z2,
	float r, float g, float b) {
	data.insert(data.end(), {x1, y1, z1, r, g, b});
	data.insert(data.end(), {x2, y2, z2, r, g, b});
}
void initGrid(int midAxis, float step) {
	std::vector<float> vertices;
	float maxCoord = midAxis * step;

	addGridLine(vertices, -maxCoord, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.35f, 0.35f, 0.35f);
	addGridLine(vertices, 0.0f, 0.0f, 0.0f, maxCoord, 0.0f, 0.0f, 0.35f, 0.35f, 0.35f);
	addGridLine(vertices, 0.0f, -maxCoord, 0.0f, 0.0f, 0.0f, 0.0f, 0.35f, 0.35f, 0.35f);
	addGridLine(vertices, 0.0f, 0.0f, 0.0f, 0.0f, maxCoord, 0.0f, 0.35f, 0.35f, 0.35f);
	addGridLine(vertices, 0.0f, 0.0f, -maxCoord, 0.0f, 0.0f, 0.0f, 0.35f, 0.35f, 0.35f);
	addGridLine(vertices, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f, maxCoord, 0.35f, 0.35f, 0.35f);

	gridVertexCount = static_cast<int>(vertices.size() / 6);

	glGenVertexArrays(1, &gridVAO);
	glGenBuffers(1, &gridVBO);

	glBindVertexArray(gridVAO);
	glBindBuffer(GL_ARRAY_BUFFER, gridVBO);
	glBufferData(GL_ARRAY_BUFFER, vertices.size() * sizeof(float), vertices.data(), GL_STATIC_DRAW);

	glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(float), (void *) 0);
	glEnableVertexAttribArray(0);

	glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 6 * sizeof(float), (void *) (3 * sizeof(float)));
	glEnableVertexAttribArray(1);

	glBindVertexArray(0);
}
void drawGrid() {
	glBindVertexArray(gridVAO);
	glDrawArrays(GL_LINES, 0, gridVertexCount);
	glBindVertexArray(0);
}
void cleanupGrid() {
	glDeleteVertexArrays(1, &gridVAO);
	glDeleteBuffers(1, &gridVBO);
}



// -- CAMERA --
struct Camera {
	float CAMERA_RADIUS = 40.0f;
	float CAMERA_THETA = 1.2f;
	float CAMERA_PHI = 0.3f;
	float prev_x = 0.0f;
	float prev_y = 0.0f;
	glm::vec3 findPosition() const {
		return sphericalToCartesian(CAMERA_RADIUS,CAMERA_THETA,CAMERA_PHI);
	}
	glm::vec3 CAMERA_POSITION = findPosition();
	bool dragging = false;
	float drag_speed = 0.005f;

	void update() {
		CAMERA_POSITION = findPosition();
	}

	void mouseFind(int button, int action, GLFWwindow* window) {
		if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_PRESS) {
			dragging = true;
			std::cerr << "dragging\n";
		} else if (action == GLFW_RELEASE) {
			dragging = false;
			std::cerr << "not dragging\n";
		}
	}
	void dragCamera(float new_x, float new_y) {
		if (dragging) {
			float dx = new_x - prev_x;
			float dy = new_y - prev_y;

			CAMERA_THETA -= dy * drag_speed;
			CAMERA_PHI += dx * drag_speed;
		}
		prev_x = new_x;
		prev_y = new_y;

		update();
	}
};

// -- MAIN --
int main() {
#ifdef __linux__
	glfwInitHint(GLFW_PLATFORM, GLFW_PLATFORM_X11);
#endif
	// -- INIT TESTS --
	if (!glfwInit()) {
		std::cerr << "failed to initialize GLFW\n";
		return -1;
	}
	glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
	glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 3);
	glfwWindowHint(GLFW_OPENGL_PROFILE, GLFW_OPENGL_CORE_PROFILE);
	glfwWindowHint(GLFW_OPENGL_FORWARD_COMPAT, GL_TRUE);

	GLFWwindow* window = glfwCreateWindow(WINDOW_WIDTH,WINDOW_HEIGHT,"atom simulation",NULL,NULL);
	if (!window) {
		std::cerr << "failed to initialize GLFW window\n";
		return -1;
	}
	glfwMakeContextCurrent(window);
	glewExperimental = true;
	if (glewInit() != GLEW_OK) {
		std::cerr << "failed to initialize GLEW\n";
		return -1;
	}

	// -- SHADERS --
	unsigned int vs = glCreateShader(GL_VERTEX_SHADER); glShaderSource(vs, 1, &vsSrc, NULL); glCompileShader(vs);
	unsigned int fs = glCreateShader(GL_FRAGMENT_SHADER); glShaderSource(fs, 1, &fsSrc, NULL); glCompileShader(fs);
	unsigned int shader = glCreateProgram(); glAttachShader(shader, vs); glAttachShader(shader, fs); glLinkProgram(shader);
	unsigned int pfs = glCreateShader(GL_FRAGMENT_SHADER);
	glShaderSource(pfs, 1, &particleFS, NULL);
	glCompileShader(pfs);

	unsigned int particleShader = glCreateProgram();
	glAttachShader(particleShader, vs);
	glAttachShader(particleShader, pfs);
	glLinkProgram(particleShader);

	// -- INIT GRID --
	glEnable(GL_DEPTH_TEST);
	initGrid(15, 1.0f);

	// -- INIT CAMERA --
	Camera camera;
	static Camera* camPtr = &camera;
	glfwSetMouseButtonCallback(window, [](GLFWwindow* w, int button, int action, int mods) {
		camPtr->mouseFind(button, action, w);
	});
	glfwSetCursorPosCallback(window, [](GLFWwindow* w, double x, double y) {
		camPtr->dragCamera((float)x, (float)y);
	});

	glm::mat4 proj = glm::perspective(glm::radians(45.0f), (float)WINDOW_WIDTH / WINDOW_HEIGHT, 0.1f, 200.0f);

	// -- INIT ATOM --
	Atom atom;
	atom.n = set_n;
	atom.l= set_l;
	atom.m = set_m;
	try {
		atom.generateParticles();

		if (!atom.particles.empty()) {
			std::cout << "First particle: "
					  << atom.particles[0].PARTICLE_POSITION.x << ", "
					  << atom.particles[0].PARTICLE_POSITION.y << ", "
					  << atom.particles[0].PARTICLE_POSITION.z << std::endl;
		}

		std::cout << "generated "
				  << atom.particles.size()
				  << " particles\n";
	}
	catch (const std::exception& e) {
		std::cerr << "PARTICLE GENERATION ERROR: "
				  << e.what() << '\n';

		glfwTerminate();
		return -1;
	}
	initParticles(atom.particles);


	while (!glfwWindowShouldClose(window)) {
		glClearColor(0.1f,0.12f,0.15f,1.0f);
		glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

		glm::mat4 view = glm::lookAt(camera.CAMERA_POSITION, glm::vec3(0.0f), glm::vec3(0.0f, 1.0f, 0.0f));
		glm::mat4 mvp = proj * view;

		glUseProgram(shader);
		glUniformMatrix4fv(glGetUniformLocation(shader, "mvp"), 1, GL_FALSE, glm::value_ptr(mvp));
		drawGrid();
		glUseProgram(particleShader);

		glUniformMatrix4fv(
			glGetUniformLocation(particleShader, "mvp"),
			1, GL_FALSE,
			glm::value_ptr(mvp)
		);

		drawParticles(static_cast<int>(atom.particles.size()));

		glfwSwapBuffers(window);
		glfwPollEvents();
	}
	cleanupGrid();
	cleanupParticles();
	glfwTerminate();
	return 0;
}