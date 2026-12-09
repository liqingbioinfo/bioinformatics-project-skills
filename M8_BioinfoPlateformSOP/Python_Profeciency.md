# From entry-level to proficiency

## Install packages (Python)
1. pip install
```
import site
print(site.getsitepackages())
```

## Function


## Dataframe

### Create a dataframe
```
```
### Add lines/columns to matrix
```
```
### Delete one line or one column
*Better select than delete*

### Sort values
```
```

###  

### Tips
1. logging
```
import logging
logging.basicConfig(
	filename=dis+"_"+batch+"_"+scores_m+'.log', # Name of the log file
	level=logging.DEBUG, # Log level (DEBUG, INFO, WARNING, ERROR, CRITICAL)
	format='%(asctime)s - %(name)s - %(levelname)s - %(message)s', # Log message format
	datefmt='%Y-%m-%d %H:%M:%S' # Date format
)
logger = logging.getLogger('mainLogger')
logger.info(xx)
logger.debug()
logger.warning()
```

2. Configure file
```
import configparser
config=configparser.ConfigParser()
config.read("configFileName.txt")
para1=config.get('Section1','dis')
para2=config.get('Section1','num')
```

3. swifter [Pandas functions more efficiently, leveraging parallel processing when possible.]
```
# Define a simple function to apply
def add_columns(row):
    return row['a'] + row['b']

# Use swifter to apply the function
df['c'] = df.swifter.apply(add_columns, axis=1)
```

3. Openpyxl
```
import openpyxl
wb = openpyxl.load_workbook('xx.xlsx')
S1 = wb['S1']
```

4. numpy.linalg as la
```
# Create a sample matrix
matrix = np.array([[1, 2], [3, 4]])

# Calculate the inverse of the matrix
inverse_matrix = la.inv(matrix)
print('Inverse Matrix:')
print(inverse_matrix)

# Calculate the eigenvalues
eigenvalues, eigenvectors = la.eig(matrix)
print('Eigenvalues:')
print(eigenvalues)
print('Eigenvectors:')
print(eigenvectors)
```

## Reference:
1.
