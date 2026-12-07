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

int NUM_PARTICLES = 500000;
int set_n = 3;
int set_l = 1;
int set_m = 0;

bool hideCorner = true;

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
	glm::vec3 PARTICLE_COLOR;
};
glm::vec3 findParticleColor(double psi, double maxPsi) {
	if (maxPsi <= 0.0) {
		return glm::vec3(0.0f);
	}
	float t = glm::clamp((float)(std::abs(psi) / maxPsi), 0.0f, 1.0f);
	float smooth = t * t * (3.0f - 2.0f * t);

	glm::vec3 positiveWhite(1.0f, 1.0f, 1.0f);
	glm::vec3 positiveYellow(1.0f, 0.917647f, 0.443137f);
	glm::vec3 midOrange(0.988235f, 0.576471f, 0.133333f);
	glm::vec3 midRed(1.0f, 0.101961f, 0.431373f);
	glm::vec3 negativePurple(0.384314f, 0.027451f, 0.780392f);
	glm::vec3 negativeBlack(0.0f, 0.0f, 0.0f);

	if (psi < 0.0f) {
		return glm::mix(negativeBlack, negativePurple, smooth * 5.0f);
	}
	else {
		if (smooth < 0.4f) {
			return glm::mix(negativePurple, midRed, smooth * 4.0f);
		}
		else if (smooth < 0.6f) {
			return glm::mix(midRed, midOrange, smooth * 3.0f);
		}
		else if (smooth < 0.8f) {
			return glm::mix(midOrange, positiveYellow, smooth * 3.0f);
		}
		else {
			return glm::mix(positiveYellow, positiveWhite, smooth * 5.0f);

		}
	}
	return negativeBlack;
}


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

	std::vector<double> psi_values;
	psi_values.reserve(NUM_PARTICLES);
	double maxPsi = 0.0;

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
		if (hideCorner == true) {
			if (p.PARTICLE_POSITION.x > 0 && p.PARTICLE_POSITION.z > 0) {
				continue;
			}
		}

		double R = findRadial(n, l, r);
		auto Y = findAngular(l, m, theta, phi);
		double psi = R * Y.real();

		psi_values.push_back(psi);
		maxPsi = std::max(maxPsi, std::abs(psi));

		particles.push_back(p);
	}
	for (int i = 0; i < particles.size(); ++i) {
		particles[i].PARTICLE_COLOR = findParticleColor(psi_values[i], maxPsi);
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
const char* particleFS =		// particle color
	"#version 330 core\n"
	"in vec3 vC;\n"
	"out vec4 F;\n"
	"void main(){\n"
	"    F=vec4(vC,1.0);\n"
	"}\n";

unsigned int particleVAO = 0;
unsigned int particleVBO = 0;
unsigned int particleColorVBO = 0;
void initParticles(const std::vector<Particle>& particles) {
	std::vector<glm::vec3> positions;
	std::vector<glm::vec3> colors;

	positions.reserve(particles.size());
	colors.reserve(particles.size());

	for (const Particle& p : particles) {
		positions.push_back(p.PARTICLE_POSITION);
		colors.push_back(p.PARTICLE_COLOR);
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

	glGenBuffers(1, &particleColorVBO);
	glBindBuffer(GL_ARRAY_BUFFER, particleColorVBO);
	glBufferData(
		GL_ARRAY_BUFFER,
		colors.size() * sizeof(glm::vec3),
		colors.data(),
		GL_STATIC_DRAW
	);
	glVertexAttribPointer(
		1, 3, GL_FLOAT, GL_FALSE,
		sizeof(glm::vec3), (void*)0
	);
	glEnableVertexAttribArray(1);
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
	glDeleteBuffers(1, &particleColorVBO);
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
	float CAMERA_RADIUS = 50.0f;
	float CAMERA_THETA = 1.2f;
	float CAMERA_PHI = 0.3f;
	double prev_x = 0.0f;
	double prev_y = 0.0f;
	glm::vec3 findCameraPosition() const {
		return sphericalToCartesian(CAMERA_RADIUS,CAMERA_THETA,CAMERA_PHI);
	}
	glm::vec3 CAMERA_POSITION = findCameraPosition();
	bool dragging = false;
	float drag_speed = 0.005f;
	float zoom_speed = 2.0f;

	void update() {
		CAMERA_POSITION = findCameraPosition();
	}

	void findMouse(int button, int action, GLFWwindow* window) {
		if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_PRESS) {
			dragging = true;
			glfwGetCursorPos(window, &prev_x, &prev_y);
			std::cerr << "dragging\n";
		} else if (button == GLFW_MOUSE_BUTTON_LEFT && action == GLFW_RELEASE) {
			dragging = false;
			std::cerr << "not dragging\n";
		}
	}
	void dragCamera(float new_x, float new_y) {
		if (dragging) {
			float dx = (float)(new_x - prev_x);
			float dy = (float)(new_y - prev_y);

			CAMERA_THETA -= dy * drag_speed;
			CAMERA_PHI += dx * drag_speed;
		}
		prev_x = new_x;
		prev_y = new_y;

		update();
	}
	void zoomCamera(float zoom) {
		CAMERA_RADIUS -= zoom * zoom_speed;
		CAMERA_RADIUS = glm::clamp(CAMERA_RADIUS, 2.0f, 150.0f);

		update();
	}

};
void scroll_callback(GLFWwindow* window, double xoffset, double yoffset) {
	Camera* camera = static_cast<Camera*>(
		glfwGetWindowUserPointer(window)
	);

	if (camera) {
		camera->zoomCamera(static_cast<float>(yoffset));
	}
}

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
	initGrid(50, 1.0f);

	// -- INIT CAMERA --
	Camera camera;
	static Camera* camPtr = &camera;
	glfwSetMouseButtonCallback(window, [](GLFWwindow* w, int button, int action, int mods) {
		camPtr->findMouse(button, action, w);
	});
	glfwSetCursorPosCallback(window, [](GLFWwindow* w, double x, double y) {
		camPtr->dragCamera((float)x, (float)y);
	});
	glfwSetWindowUserPointer(window, &camera);
	glfwSetScrollCallback(window, scroll_callback);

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
