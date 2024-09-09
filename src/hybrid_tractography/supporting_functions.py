from PIL import Image
import nibabel as nib
import os
import numpy as np
import matplotlib.pyplot as plt

def load_coords(file, mri):
    
    # Load the x, y, and z components from the TIFF files
    x = np.array(Image.open(f'{file}_x.tif'), dtype=np.float64)
    # Get the dimensions of the MRI mask
    s1, s2, s3 = mri.shape
    # Initialize the coordinates array
    c = np.empty((x.shape[0], x.shape[1], 3), dtype=np.float64)
    # Normalize and scale the coordinates
    c[:, :, 1] = x / 255.0 * s1  # x coordinate
    c[:, :, 0] = np.array(Image.open(f'{file}_y.tif'), dtype=np.float64) / 255.0 * s2  # y coordinate
    c[:, :, 2] = np.array(Image.open(f'{file}_z.tif'), dtype=np.float64) / 255.0 * s3  # z coordinate
    # Convert from zero-based indexing to one-based indexing
    c += 1
    
    return c

def load_vector(file):
    
    # Load the x, y, and z components from the TIFF files
    x = np.array(Image.open(f'{file}_x.tif'), dtype=np.float64)
    y = np.array(Image.open(f'{file}_y.tif'), dtype=np.float64)
    z = np.array(Image.open(f'{file}_z.tif'), dtype=np.float64)
    # Combine the components into a 3D array
    v = np.stack((x, y, z), axis=-1)
    # Normalize the values to the range [-1, 1]
    v = v / 255.0  # Convert to range [0, 1]
    v = v * 2 - 1  # Convert to range [-1, 1]
    
    return v

def read_nifti(file_path):
    """ Read a NIfTI file and return the data. """
    nifti_img = nib.load(file_path)
    
    return nifti_img.get_fdata()


def plot_images(image_directory,image_filenames):
    image_paths = [os.path.join(image_directory, filename) for filename in image_filenames]

    # Load the images
    images = [Image.open(img_path) for img_path in image_paths]


    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    for i, ax in enumerate(axes):
        ax.imshow(images[i],cmap='gray')
        ax.axis('off')  # Turn off axis

    plt.show()

# import IPython.display as display
# from fsl.utils.run import runfsl

# def render(cmdline):
    
#     prefix = '-of screenshot.png -hl -c 2 '
    
#     prefix = 'render ' + prefix
#     runfsl(prefix + cmdline, env={})
#     return display.Image('screenshot.png')

# def plot_images(image_directory, image_filenames, cmap='viridis', colorbar_shrink=0.8):

#     image_paths = [os.path.join(image_directory, filename) for filename in image_filenames]

#     # Load the images
#     images = [Image.open(img_path) for img_path in image_paths]

#     # Create subplots
#     fig, axes = plt.subplots(1, 3, figsize=(15, 5))

#     for i, ax in enumerate(axes):
#         # Convert image to numpy array for color mapping
#         image_array = np.array(images[i])
        
#         # Display the image with colormap
#         img_plot = ax.imshow(image_array, cmap=cmap)
#         ax.axis('off')  # Turn off axis

#         # Add a color bar
#         fig.colorbar(img_plot, ax=ax, shrink=colorbar_shrink)

    # plt.show()

# Example usage:
# plot_images('path_to_your_directory', ['image1.tif', 'image2.tif', 'image3.tif'], cmap='gray', colorbar_shrink=0.8)

# Example usage:
# display_tiff_image_with_colorbar('your_image.tif', figsize=(10, 10), cmap='gray')
