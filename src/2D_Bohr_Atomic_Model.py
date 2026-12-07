import sys
import math
import random

from PySide6.QtWidgets import QApplication,QWidget
from PySide6.QtGui import QPainter,QColor,QPen,QBrush
from PySide6.QtCore import Qt,QPointF,QTimer


# -- Constants --
WIDTH = 800
HEIGHT = 600

# Distance between energy levels
ORBIT_DISTANCE = 50
DEEXCITE_TIME = 90

# For waves
LENGTH = 150		# Wave Length (different from lambda = WAVELENGTH); length of the drawn wave
WAVELENGTH = 70
AMPLITUDE = 30
FREQUENCY = 4
k = (2*math.pi) / WAVELENGTH
OMEGA = 2*math.pi*FREQUENCY


class run2DAtom(QWidget):
	def __init__(self):
		super().__init__()

		self.setWindowTitle("atom sim")
		self.resize(WIDTH,HEIGHT)

		self.atoms = []
		self.atoms.append(Atom(QPointF(WIDTH/2,HEIGHT/2)))

		self.waves = []
		self.appendWave(Wave(QPointF(0,HEIGHT/2),QPointF(1,0),1))

		self.timer = QTimer(self)
		self.timer.timeout.connect(self.run)
		self.timer.start(10)

	def paintEvent(self,event):
		painter = QPainter(self)
		painter.fillRect(self.rect(), QColor("white"))

		for atom in self.atoms:
			atom.draw(painter)

		for wave in self.waves:
			wave.draw(painter)

	def run(self):
		dt = 0.01

		for atom in self.atoms:
			for particle in atom.particles:
				particle.update(atom.pos,self)

		for wave in self.waves:
			wave.update(dt)

			for wavePoint in wave.wavePoints:
				wavePointPos = wave.findWavePointPos(wavePoint.distance)
				
				for atom in self.atoms:
					for particle in atom.particles:
						if particle.charge != -1:
							continue
						
						dx = particle.pos.x() - wavePointPos.x()
						dy = particle.pos.y() - wavePointPos.y()

						dist = math.hypot(dx, dy)

						if dist <= 1:
							wave.energy = 0

							particle.n += 1
							particle.excitedTimer = DEEXCITE_TIME


		self.update()

	def appendWave(self,wave):
		self.waves.append(wave)






# -- Particle --
class Particle:
	def __init__(
		self,
		pos: QPointF,
		charge: int,

		# Implement Bohr's model with energy levels
		n: int		# Energy level
	):
		self.pos = pos
		self.center = QPointF(
			self.pos.x() - n*ORBIT_DISTANCE,
			self.pos.y()
		)
		self.charge = charge
		self.angle = 0.0

		self.n = n
		self.excitedTimer = 0.0



	def draw(self,painter):
		# Orbital line for Electron
		if self.charge == -1:
			painter.setPen(QColor("grey"))
			painter.setBrush(Qt.BrushStyle.NoBrush)

			i = 0
			while i <= self.n:
				painter.drawEllipse(
					self.center,
					i*ORBIT_DISTANCE,
					i*ORBIT_DISTANCE
				)
				i += 1

		# Proton is red, electron is blue, neutron is grey
		if self.charge == 1:
			radius = 10
			color = QColor("red")
		elif self.charge == -1:
			radius = 6
			color = QColor("blue")
		elif self.charge == 0:
			radius = 10
			color = QColor("grey")

		painter.setBrush(QBrush(color))

		painter.drawEllipse(
			self.pos,
			radius,
			radius
		)


	def update(self,center,run):
		if self.charge != -1:
			return

		self.angle += 0.05

		self.pos = QPointF(
			center.x() + math.cos(self.angle)*self.n*ORBIT_DISTANCE,
			center.y() + math.sin(self.angle)*self.n*ORBIT_DISTANCE
		)


		# Timer until electron jumps down energy level
		if self.n == 1:
			return

		if self.excitedTimer <= 0.0:
			self.excitedTimer = DEEXCITE_TIME

		if self.excitedTimer >= 0.0:
			self.excitedTimer -= 1

		if self.excitedTimer <= 0.0:
			self.n -= 1
			# When en electron jumps down an energy level, it emits a photon of the right energy level
			energy = -13.7*(1/self.n**2 - 1/(self.n+1)**2)
			run.appendWave(Wave(self.pos,QPointF(random.random(),random.random()),energy))

		# When a photon of the right energy gets near an electron, absorb the photon



# -- Atom --
class Atom:
	def __init__(
		self,
		pos: QPointF,
	):
		self.pos = pos
		self.particles = []
		
		self.particles.append(Particle(self.pos,1,0))		# Proton

		# ENERGY LEVEL
		n=3

		self.particles.append(Particle(						# Electron
			QPointF(self.pos.x() + n*ORBIT_DISTANCE,
			self.pos.y()
		),-1,n))


	def draw(self,painter):
		for particle in self.particles:
			particle.draw(painter)






# Implementation of Wave-Particle Duality and Schroedinger's Equation


# -- WavePoint --
class WavePoint:
	def __init__(
		self,
		distance
	):
		self.distance = distance







# -- Wave --
class Wave:
	def __init__(
		self,
		pos: QPointF,
		direction: QPointF,
		energy: float,
		phase: float = 0.0
	):
		self.pos = pos

		# Magnitude of direction 2D Vector
		mag_direction = math.hypot(direction.x(),direction.y())

		self.normDirection = QPointF(		# Direction with magnitude of 1
			direction.x() / mag_direction,
			direction.y() / mag_direction
		)
		self.perpendicular = QPointF(
			-self.normDirection.y(),
			self.normDirection.x()
		)
		self.travelDistance = 0.0
		self.speed = OMEGA/k

		self.energy = energy
		self.phase = phase

		self.wavePoints = []


		# Wave starts at pos, and ends at LENGTH
		distance = 0
		while distance <= LENGTH:
			self.wavePoints.append(WavePoint(distance))
			distance += 1

	def draw(self,painter):
		if self.energy == 0:
			return

		painter.setPen(QColor("orange"))
		previousPoint = None

		for wavePoint in self.wavePoints:
			drawPos = self.findWavePointPos(wavePoint.distance)

			if previousPoint is not None:
				painter.drawLine(previousPoint,drawPos)

			previousPoint = drawPos

	def update(self,dt):
		self.phase -= 0.1
		self.travelDistance += self.speed*dt

	def findWavePointPos(self,wavePointDistance):
		
		displacement = AMPLITUDE * math.sin(k*wavePointDistance - self.phase)

		x = self.pos.x() + self.normDirection.x() * (wavePointDistance+self.travelDistance)
		y = self.pos.y() + self.normDirection.y() * (wavePointDistance+self.travelDistance)

		drawPos = QPointF(
			x + self.perpendicular.x() * displacement,
			y + self.perpendicular.y() * displacement
		)

		return drawPos 



app = QApplication(sys.argv)

_2DAtom = run2DAtom()
_2DAtom.show()

sys.exit(app.exec())


